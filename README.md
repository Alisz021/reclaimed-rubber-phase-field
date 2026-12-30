# Reclaimed rubber fracture models

**Sensitivity of Peak Load Rankings to Resistance Mapping in Image-Based Phase-Field Models of Reclaimed Rubber Blends**

Ali Zanganeh and Gholamreza Pircheraghi  
Polymeric Materials Research Group, Sharif University of Technology

This repository provides the numerical inputs, C++ solvers, Python analysis scripts and tabulated results for the image-based mechanics study. It starts from processed descriptor fields. The original SEM micrographs, molecular trajectories, private correspondence and manuscript files are excluded.

## Results to reproduce

| Nodes per side | Load intervals | Ranking reversals | Comparisons |
|---:|---:|---:|---:|
| 41 | 28 | 251 | 288 |
| 41 | 56 | 250 | 288 |
| 61 | 28 | 254 | 288 |
| 61 | 56 | 252 | 288 |
| 81 | 56 | 14 | 16 |

The last row tests a targeted subset. Across all four complete designs, 239 comparisons reversed in every design, 26 never reversed and 23 changed classification. The comparisons reuse the same image fields. They quantify sensitivity to model assumptions and do not estimate the probability of physical fracture.

See [stability.csv](stability.csv) for the aggregate results, [persistent.csv](persistent.csv) for individual classifications and [matched.csv](matched.csv) for the spatial rearrangement analysis.

## Quick review without a solver run

From this directory use Python 3.12 with the versions in requirements.txt. Work on a copy.

    sha256sum -c SHA256SUMS
    python -m pip install -r requirements.txt
    python verify.py
    python paired.py
    python factorial.py

The checker compares signed contrasts with saved peaks, recomputes classifications and variance contributions, and checks reaction work, peak locations and sign counts. The last two commands rewrite the corresponding summaries. Stochastic inputs are fixed by the saved peaks in runs.csv. No LAMMPS installation or image file is required. SI microscopy and molecular checks are separate from this mechanics package.

## Full mechanics calculation

Use Linux or WSL with g++ and bash. Copy to a fresh folder before running.

    bash run.sh

run.sh saves the distributed extension as extended_reference.csv and starts with an empty extension file. extend.py uses up to eight processes. It can take substantial time. To resume an interrupted factorial run in the same folder, run python extend.py followed by python factorial.py. Use a clean folder when changing any inputs. additional.py skips completed histories. The stored descriptor arrays in maps.npz are tanh(z) after image processing and resampling, before rotation, sign and mean normalization. Keys identify field, grid and descriptor (0 gradient, 1 Laplacian). The code uses the same arrays for both signs. The processed arrays are supplied only for the sizes used here. The underlying source crops and cross-panel search are excluded. The 100 per-field surrogate histories are represented by their peaks. Use python reconstruct.py to regenerate one seed per field and python reconstruct.py --all to regenerate all 1000 permutations and recompute 2000 peaks from the gradient maps. Compare the three delta columns with zero. FFT ordering can vary across platforms. Original molecular trajectories are outside this archive.

## File guide

* 3-1 versus 5-1, 3-2 versus 5-2, 4-1 versus 2-1 and 4-2 versus 2-2 are 20 I, 20 II, 80 I and 80 II. The first field of each pair is ST. Positive contrast means a larger dimensionless peak for ST.
* grid.csv contains the 41/28 reference and separate baseline controls. extended.csv adds 41/56, 61/28, 61/56 and the 81/56 subset. The two numbers are nodes per side and planned intervals. A rotation is the number of array quarter turns. Amplitude times sign gives beta. Each job yields one peak, a maximum final damage increment and a maximum iteration count. Across designs some settings are deliberately repeated.
* fast.cpp stores the symbolic elimination pattern, skips multiplication by zero and avoids resolving an unchanged active set. checkfast.csv compares the baseline against solver.cpp. No change was made to the stopping threshold. The same executable must use one process per worker.
* allcontrasts.csv gives the signed effects. stability.csv counts changes from the reference. changed_sign refers to individual contrasts across discretizations, not sign reversal under the two resistance assumptions. byview.csv separates the four pairs. persistent.csv counts how many full discretizations exhibited reversal. components.csv reports the 31 contributions for each complete design as fractions. See thresholds.csv for reference-only near-tie exclusions.
* runs.csv holds the earlier ensemble and controls. matched.csv is the direct comparison of the two empirical marginal distributions. screen.csv is the prior-panel overlap diagnostic at two resolutions. Neither the combinations nor rotations are specimens.
* fem.csv and curves.csv cover prior tensile histories including the two unnotched checks. extra_curves.csv, boundary.csv and extra_pairs.csv combine the core 33-node histories with the newer grip, mesh and adaptive checks. Blanks denote absent combinations. In profiles.csv rows 0 to 32 start at the lower loading boundary. Positions are normalized by the sum of the first post-peak damage increment. Local optimization can give different branches across platforms. Diagnostics after a load drop are not material fracture energies.
* For figures 13–15 and S12–S13 run python newplots.py after generating histories, with TNR pointing to a licensed Times New Roman Bold font if available. The file names Fig102 and Fig103 correspond to S12 and S13. Matplotlib uses a serif fallback when necessary.
