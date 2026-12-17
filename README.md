# Wavelength Dependence Quantifier (DAOStarFinder)

This script measures how a star's centroid position shifts with wavelength across the slices of a set of spectral data cubes. It was written for the Europa data reduction, where a calibration star (e.g. HIP35818) is used to characterize the wavelength-dependent drift for a given epoch. The resulting per-slice offsets are saved to CSV so they can be applied as a correction later in the reduction.

## How It Works

1. All cube files (`cube*.fits`) in the star's `cubes/` folder are loaded into a single array with shape `(nfiles, nwaves, ny, nx)`.
2. For every file and every wavelength slice, the background is estimated with `sigma_clipped_stats` (3σ clipping), and `DAOStarFinder` is run on the background-subtracted image. The brightest detected source is taken as the star, and its x and y centroids are recorded.
3. The centroids are saved to `saved_centroid.npz` so the detection step does not need to be repeated on later runs.
4. The centroids are averaged across all files for each slice (NaNs ignored), and a polynomial (degree 2 by default) is fit to the mean x and y positions over slices 8 to 84.
5. The script reports the fit, the RMS error of the fit, and the total drift across the band.
6. The mean positions are converted to offsets relative to slice 8. Slices outside the 8 to 84 range are set to zero. These offsets are written to CSV.

## Requirements

- Python 3
- `numpy`
- `matplotlib`
- `astropy`
- `photutils`

Install with:

```bash
pip install numpy matplotlib astropy photutils
```

## Configuration

All settings are at the top of `main()`:

| Variable | Description |
|---|---|
| `do_saved_data` | `0` runs DAOStarFinder on every slice and saves the results. `1` loads the previously saved centroids from `saved_centroid.npz`. |
| `do_interpolate` | `1` applies manual corrections to specific bad slices. See [Manual Interpolation](#manual-interpolation). Only applies when `do_saved_data = 1`. |
| `epochName` | Label used in plot titles (e.g. `"Epoch 6"`). |
| `mainFolder` | Root data directory. |
| `star` | Name of the star folder (e.g. `"HIP35818"`). |
| `degree` | Degree of the polynomial fit to the mean centroids. |

The DAOStarFinder parameters (`fwhm=2.5`, `threshold=3.0 * std`) are set inside the detection loop.

## Usage

Before running, open the script and update the settings at the top of `main()` for the dataset you are working on:

- `mainFolder`: path to the root data directory for that epoch (e.g. `'D:/Europa_6_Data/'`)
- `star`: name of the star folder inside `mainFolder` (e.g. `'HIP35818'`)
- `epochName`: label for the plot titles (e.g. `"Epoch 6"`)
- `do_saved_data`: `0` or `1`, explained below
- `do_interpolate`: leave at `0` until you have checked the results (see [Manual Interpolation](#manual-interpolation))

On the first run for a new epoch or star, set `do_saved_data = 0` so the centroids are computed and saved:

```bash
python wavelength_dependence_quantifier_DAOstarfinder.py
```

After that, set `do_saved_data = 1` to skip the detection step. You only need to rerun with `do_saved_data = 0` if you change the DAOStarFinder settings (FWHM or threshold). Changing the polynomial degree does not require recomputing the centroids.

Each plot window must be closed before the script continues to the next step.

## Manual Interpolation

Some slices may give bad centroids, usually near the edges of the band where the signal is weaker. This shows up as a jump or outlier in the mean values. There is no automatic detection for these, so they have to be found and fixed by hand for each epoch.

1. Run the script with `do_saved_data = 1` and `do_interpolate = 0`.
2. Look at the plots and the printed `MEAN X VALUES` and `MEAN Y VALUES` to find which slices are off.
3. Open the script and add your corrections under `if do_interpolate:`. Each correction replaces a bad slice in `final_x` or `final_y` with a value based on good neighboring slices. For example:

   ```python
   if do_interpolate:
       # Epoch 5
       final_x[83] = (mean_x[84] + mean_x[81]) / 2   # average of neighbors
       final_x[82] = (mean_x[84] + mean_x[81]) / 2
       final_y[83] = final_y[82]                     # copy nearest good slice
       final_y[84] = final_y[82]
   ```

4. Set `do_interpolate = 1` and run the script again. Check the final plots to make sure the bad slices are fixed.

Things to keep in mind:

- The array index is the slice number, so `final_x[83]` is slice 83.
- Use `mean_x` and `mean_y` (the original values) as the source when averaging, so one correction doesn't feed into another.
- Corrections are applied before the offsets relative to slice 8 are calculated. If slice 8 itself is bad, fix it here too, because every other offset depends on it.
- The corrections are specific to each epoch. Comment out the previous epoch's corrections before adding new ones, and label each block with its epoch so you can tell them apart.
- Interpolation is turned off automatically when `do_saved_data = 0`.

## Outputs

**Plots**
- Centroid x and y vs. wavelength slice for every file, with the mean values and the polynomial fit overlaid.
- Offsets relative to slice 8 vs. wavelength slice.
- Offset x vs. offset y for slices 8 to 84.

**Console**
- Polynomial coefficients and RMS fit error for x and y
- Total drift between slices 8 and 84
- Mean x and y centroid for each slice in the range
- Final offset for every slice

**Files** (written to `mainFolder`)
- `mean_x_wavelength_dependence.csv`
- `mean_y_wavelength_dependence.csv`

Each file has one value per wavelength slice. These are overwritten on every run, so rename or move them before processing a different epoch.

## Notes

- The fit range (slices 8 to 84) and the y-axis limits on the first figure are hardcoded and may need adjusting for other datasets.
- Only the brightest source in each slice is kept. If another bright source or artifact is present in the field, the centroid may be wrong for that slice.
- If fewer than four valid slices are available for the fit, the polynomial is not computed and the script will fail when printing the results.
