print("Importing libraries...")
from astropy.io import fits
import numpy as np
import glob
import math
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from numpy.polynomial import Polynomial
import os
print("Imported.")

def main():
    """
    ONLY need to change `do_saved_data` if you change fwhm or std regarding DAOStarFinder

    - changing model polynomial degree does not require resaving the centroid data
    
    """

    do_saved_data = 1
    do_interpolate = 0
    epochName = "Epoch 6"
    mainFolder = 'D:/Europa_6_Data/'
    star = 'HIP35818'

    #print(fits.getdata(mainFolder + star+"/cubes/cube_lm_260227_009027.fits").shape)
    print("Loading files...")
    folder = mainFolder+star+"/cubes/"

    saved_centroid_file = os.path.join(folder, "saved_centroid.npz")
    if do_saved_data == 1 and not os.path.exists(saved_centroid_file):
        print(f"WARNING: Saved centroid file does not exist at {saved_centroid_file}")
        return

    files = sorted(glob.glob(folder + "cube"+"*.fits"))
    if len(files) == 0:
        print("ERROR: no files found.")
        return
    print(f"{len(files)} found in folder.")
    print("Sorting...")
    cube = np.array([fits.getdata(f) for f in files])
    nfiles, nwaves, ny, nx = cube.shape
    print(f"Cube shape: {nfiles}, {nwaves}, {ny}, {nx}")

    if do_saved_data == 1:
        print("Using saved centroid data. Loading from file...")
        loaded_data = np.load(saved_centroid_file)
        x_centroids = loaded_data['x']
        y_centroids = loaded_data['y']
    else: 
        print("No saved centroid data found. Running DAOStarFinder...")
        # Pre-allocate arrays with NaNs matching the new dimensions (nfiles, nwaves)
        x_centroids = np.full((nfiles, nwaves), np.nan)
        y_centroids = np.full((nfiles, nwaves), np.nan)

        # Iterate over files first, then wavelengths
        for f in range(nfiles):
            print(f"Plotting file number {f+1}")
            for w in range(nwaves):
                # takes a slice of all xy at f frame and w wavelength (slice)
                image = cube[f, w, :, :]
                
                # Skip slices that are all NaNs or zeros
                if np.all(np.isnan(image)) or np.sum(image) == 0:
                    print("WARNING: Entire image is NaN.")
                    continue

                # any pixels out of 3 std of the median of all pixels gets masked out (stars)
                # recalculates median and std of the unmasked pixels (background)
                # mean - average background sky level
                # median - median background sky level
                # std - standard deviation of the background (ie background noise)
                mean, median, std = sigma_clipped_stats(image, sigma=3.0)
                
                if std == 0:
                    std = 1e-5 
                    print(f"WARNING: Standard deviation for wavelength slice {w} is zero. Reset to 1e-5")

                # FWHM is the MINIMUM size requirement
                daofind = DAOStarFinder(fwhm=2.5, threshold=3.0 * std)
                sources = daofind(image - median)
                
                if sources is not None and len(sources) > 0:
                    sources.sort('flux', reverse=True) # sorts possible sources from highest to lowest
                    best_star = sources[0]
                    
                    # Store coordinates in the (nfiles, nwaves) array structure
                    x_centroids[f, w] = best_star['x_centroid']
                    y_centroids[f, w] = best_star['y_centroid']
        print("Calculations complete. Saing data to file for next time...")
        np.savez_compressed(saved_centroid_file, x=x_centroids, y=y_centroids)
        print("File saved.")

    # 2 vertically stacked subplots that share X-axis
    print("Plotting graphs...")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    # generate equally spaced 
    w_indices = np.arange(nwaves)
    w_fit_range = np.arange(8, 84+1)

    # ignores NaN values
    mean_x = np.nanmean(x_centroids, axis=0)
    mean_y = np.nanmean(y_centroids, axis=0)

    # plot data of ALL files
    for f in range(nfiles):
        ax1.plot(x_centroids[f, :], color='blue', alpha=0.1)
        ax2.plot(y_centroids[f, :], color='red', alpha=0.1)
    

    # 2. Create the mask for the mean data: Must be within lambda 8-84 AND not NaN
    mask_range = (w_indices >= 8) & (w_indices <= 84)
    valid_x_mean = mask_range & ~np.isnan(mean_x)
    valid_y_mean = mask_range & ~np.isnan(mean_y)

    # Plot the master model curve
    degree= 2
    if np.sum(valid_x_mean) > 3:
        poly_x = Polynomial.fit(w_indices[valid_x_mean], mean_x[valid_x_mean], deg=degree)
        # Plot the single master model in thick black
        ax1.plot(w_fit_range, poly_x(w_fit_range), color='black', alpha=1.0, linewidth=2.5)

        residuals_x = mean_x[valid_x_mean] - poly_x(w_indices[valid_x_mean])
        rmse_x = np.sqrt(np.mean(residuals_x**2))

    # 4. Fit and plot the master Y curve
    if np.sum(valid_y_mean) > 3:
        poly_y = Polynomial.fit(w_indices[valid_y_mean], mean_y[valid_y_mean], deg=degree)
        ax2.plot(w_fit_range, poly_y(w_fit_range), color='black', alpha=1.0, linewidth=2.5)

        residuals_y = mean_y[valid_y_mean] - poly_y(w_indices[valid_y_mean])
        rmse_y = np.sqrt(np.mean(residuals_y**2))

    ax1.plot(mean_x, marker = '+', color = 'orange', markersize = 4, lw=1)
    ax2.plot(mean_y, marker = '+', color = 'limegreen', markersize = 5, lw=1)


    print("Formatting...")
    # Formatting the X_center vs Lambda graph (Top)
    ax1.set_ylabel('X Centroid (pixels)')
    ax1.set_ylim(31,36)
    ax1.set_title(f'Centroid Positions vs. Wavelength [{epochName}]' )
    ax1.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax1.axvline(x=8, color = 'gray', ls='--')
    ax1.axvline(x=84, color = 'gray', ls='--')
    ax1.grid(True, linestyle='--', alpha=0.6)

    # Formatting the Y_center vs Lambda graph (Bottom)
    ax2.set_xlabel('Wavelength (\u03bb)')
    ax2.set_ylabel('Y Centroid (pixels)')
    ax2.set_ylim(33,39)
    ax2.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax2.axvline(x=8, color = 'gray', ls='--')
    ax2.axvline(x=84, color = 'gray', ls='--')
    ax2.grid(True, linestyle='--', alpha=0.6)

    print("Displaying figures...")
    plt.tight_layout()
    plt.show()
    print("Figures closed.")

    print("\n--- Model Results ---")
    print(f"X Polynomial Degree {degree}: {poly_x}")
    print(f"X Fit Error (RMSE): {rmse_x:.2f} pixels")
    print("---------------------")
    print(f"Y Polynomial Degree {degree}: {poly_y}")
    print(f"Y Fit Error (RMSE): {rmse_y:.2f} pixels")

    delta_x = poly_x(84) - poly_x(8)
    delta_y = poly_y(84) - poly_y(8)

    print(f"\n--- Band Drift (Lambda 8 to 84) ---")
    print(f"Total X Shift: {delta_x:.2f} pixels (Abs: {abs(delta_x):.2f} px)")
    print(f"Total Y Shift: {delta_y:.2f} pixels (Abs: {abs(delta_y):.2f} px)")

    print(f"\n ---------- MEAN X VALUES -------- ")
    for i in range(8, 84+1):
        print(f"Slice {i} = {mean_x[i]:.2f}")



    print(f"\n ---------- MEAN Y VALUES -------- ")
    for i in range(8, 84+1):
        print(f"Slice {i} = {mean_y[i]:.2f}")


    print("-------- Interpolating X and Y mean values ----------- ")

    final_x = mean_x.copy()
    final_y = mean_y.copy()

    if do_saved_data == 0 and do_interpolate == 1:
         do_interpolate = 0

    if do_interpolate:

        # # epoch 5
        # final_x[83] = (mean_x[84]+mean_x[81])/2
        # final_x[82] = (mean_x[84]+mean_x[81])/2
        # final_y[83] = final_y[82]
        # final_y[84] = final_y[82]
        pass


    # final_y[78] = (mean_y[77]+mean_y[79])/2

    start_x_val = final_x[8]
    start_y_val = final_y[8]

    for ii in range(0, len(final_x)):
        if ii < 8 or ii >84:
            final_x[ii] = 0
            final_y[ii] = 0
        if ii >=8 and ii <=84:
            final_x[ii] = final_x[ii]- start_x_val
            final_y[ii] = final_y[ii]- start_y_val


    for i in range(0, len(final_x)):
            print(f"X Slice {i} = {final_x[i]:.2f}")
    for i in range(0, len(final_y)):
                print(f"Y Slice {i} = {final_y[i]:.2f}")

    fig, (ax1,ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

    ax1.plot(final_x, marker='+')
    ax2.plot(final_y, marker='+')
    ax1.axvline(x=8, color = 'gray', ls='--')
    ax1.axvline(x=84, color = 'gray', ls='--')
    ax1.grid(True, linestyle='--', alpha=0.6)
    ax1.set_title(epochName)

    ax2.axvline(x=8, color = 'gray', ls='--')
    ax2.axvline(x=84, color = 'gray', ls='--')
    ax2.grid(True, linestyle='--', alpha=0.6)
   

    print("Saving mean values to disk...")
    np.savetxt(mainFolder+'mean_x_wavelength_dependence.csv', final_x, delimiter=',', fmt='%.6f')
    np.savetxt(mainFolder+'mean_y_wavelength_dependence.csv', final_y, delimiter=',', fmt='%.6f')

    plt.show()

    fig, ax = plt.subplots(1,1, figsize=(10, 8))
    ax.plot(final_x, final_y, marker='+', ls='')
    ax.set_xlabel('x position')
    ax.set_ylabel('y position')
    ax.set_title(r"Final x-y position [for $\lambda$ slices 8-84] " + epochName)
    plt.axis('equal')
    ax.grid(True,ls='--', alpha=0.6)
    plt.show()

    print(f"final x length: {len(final_x)}")
    print(f"\n\nComplete.")

main()
