# GIAnT-MATLAB

**GIAnT** (Glutamate Imaging Analysis Toolbox) is a MATLAB pipeline for processing glutamate imaging data.

<img width="1594" height="300" alt="GIAnT_schematic" src="GIAnT_schematic_horizontal.png" />

## Install

### MATLAB

Tested from **MATLAB R2023b** onward.

**Required toolboxes**
* Parallel Computing Toolbox
* Image Processing Toolbox
* Optimization Toolbox
* Signal Processing Toolbox
* Statistics and Machine Learning Toolbox

Clone this repository and add it and its subfolders to the MATLAB path, leaving out `tests/`:

```matlab
repo = '/path/to/GIAnT-MATLAB';
p = strsplit(genpath(repo), pathsep);
addpath(strjoin(p(~startsWith(p, [repo filesep 'tests'])), pathsep));
```

Do **not** add `tests/` to the path. It contains test fakes with the same names as real functions and classes (e.g. `slap2.Slap2DataFile`, `Fast_BigTiff_Write`) that would replace them when running the pipeline. The unit tests add these folders themselves.

Also add any external packages below to the path (e.g. `addpath(genpath(...))`).

### External packages

* **[Fast_Tiff_Write](https://github.com/rharkes/Fast_Tiff_Write)** — required for motion-correction TIFF writing (`Fast_BigTiff_Write`). Use commit [`ddd50c3286ff5b013d1f0478e8a5bd0d60978a75`](https://github.com/rharkes/Fast_Tiff_Write/commit/ddd50c3286ff5b013d1f0478e8a5bd0d60978a75). Do **not** use a later revision without checking TIFF orientation compatibility (upstream changed orientation after this commit).

  ```bash
  git clone https://github.com/rharkes/Fast_Tiff_Write.git
  cd Fast_Tiff_Write
  git checkout ddd50c3286ff5b013d1f0478e8a5bd0d60978a75
  ```

* **[NoRMCorre](https://github.com/flatironinstitute/NoRMCorre)** — required for the default (`StripRegistration`) motion-correction path.

* **SLAP2 data reader (only needed for SLAP2 data)** — add one of:
  - **[Slap2DataReader](https://github.com/m-xie/Slap2DataReader)**
  - **`slap2` from MBF Bioscience**

## How to run (default / non-SLAP2)

Typical flow for standard multi-TIFF / ScanImage-style recordings:

1. **`buildTrialTable`** — choose a data folder (and optional save folder). Writes `trial_table.h5` under the save directory.
2. **`StripRegistration`** — select that `trial_table.h5` (or pass its path). Writes registered TIFFs and `*_ALIGNMENTDATA.h5` under `motion_correction/`. Requires NoRMCorre and Fast_Tiff_Write on the path.
3. **Optional: `annotateROIs`** — draw exclude / soma ROIs; writes `annotations.h5`.
4. **`SILo`** — select the same `trial_table.h5` (or its folder). In the parameter GUI, leave **`isSLAP2`** as `false` (default). Writes `experiment_summary.h5` and `per_trial_summary.h5` under `source_extraction/`.

Example (interactive prompts omitted when paths are passed):

```matlab
buildTrialTable;                          % or buildTrialTable(datadr, savedr)
StripRegistration;                        % or StripRegistration(pathToTrialTable)
% annotateROIs;                           % optional
SILo;                                     % or SILo(pathToTrialTable)  % isSLAP2 = false
```

## How to run (SLAP2)

1. **`buildTrialTableSLAP2`** — builds `trial_table.h5` (including `slap2_info`) for SLAP2 `.dat` / metadata layouts.
2. **Motion correction** — choose one:
   - **`MultiRoiRegistration`** — multi-ROI raster SLAP2
   - **`BandRegistration`** — band-scan SLAP2  
   Requires a SLAP2 reader and Fast_Tiff_Write on the path (NoRMCorre is not used on these paths).
3. **Optional: `annotateROIs`** — uses post-acquisition annotations from `postAcquisitionAnnotation` if present (see [Post-acquisition annotations](#post-acquisition-annotations-slap2))
4. **`SILo`** — in the parameter GUI, set **`isSLAP2`** to `true`. `SILo` extracts sources from `MultiRoiRegistration` output only: its trial loader censors motion frames with `recNegErr`, which `BandRegistration` does not write.

```matlab
buildTrialTableSLAP2;
MultiRoiRegistration;   % SILo cannot use BandRegistration output (step 4)
% annotateROIs;
SILo;                   % isSLAP2 = true
```

**Reference stacks (note, December 2026).** `BandRegistration`, `MultiRoiRegistration` with `refStackTemplate`, and the trial table's `slap2_info/ref_stack` use the reference stacks (`*-REFERENCE*.tif`) that the SLAP2 acquisition software computed. That software has a new reference stack builder (`slap2.util.computeReferenceImage` in the vidriotech/slap2 repository, merged on 11 December 2026), which estimates the motion of every scanned line in 3D, unwarps rolling-shutter shear, keeps adjacent planes continuous in Z and leaves sheared or Z-jumped frames out of the average, where the earlier builder averaged frames after integer shifts. Recalculating the reference stacks of earlier sessions with it, from their raw stack recordings, will improve reference quality. The legacy stacks of 885233_2026-10-02, for example, correlate with the recorded trial-mean images at only 0.44 (path 1) and 0.88 (path 2), and path 2's stack matches the data about as well at a second depth 7 µm away from the first, consistent with a Z discontinuity in the stack. To rebuild a session's stacks:

- Move the legacy `-REFERENCE` files outside the session folder first, and note their names. `buildTrialTableSLAP2` and `BandRegistration` both search its subfolders, so a second matching file there gives a duplicate-stack error or the old stack. `buildTrialTableSLAP2` reads each path's `CONFIG1` stack and `BandRegistration` its `CONFIG2` stack; where that configuration is missing, both take any `*DMD<n>*-REFERENCE*` file: `buildTrialTableSLAP2` then stops if it finds more than one ("Too many reference stacks found"), and `BandRegistration` uses the first it finds. So where a path lacks either configuration, run these searches on the session folder before moving anything, to see which file each reader took.
- `computeReferenceImage` returns the stack without saving it. To write the file GIAnT reads, run `slap2.util.ReferenceStackBuilder.runPythonGpu(rawStackTif, 'OutTif', legacyPath)` on the raw stack recording of every imaging path, where `legacyPath` is the path of the legacy stack it replaces (its subfolder of the session folder, and its name with `DMD<n>` and `CONFIG<k>`), so that the new stack is found where the old one was. It needs the slap2 package on the path and a Python with PyTorch (`SLAP2_REFSTACK_PYTHON`). If a path has both a `CONFIG1` and a `CONFIG2` stack, rebuild every configuration it had, each under its own legacy name: otherwise the reader of a missing configuration (`CONFIG2` for `BandRegistration`) falls back to another configuration's stack without warning. If it lacks either, put back only the rebuilt stacks of the files the readers took, at those files' paths, and keep its other rebuilt configurations outside, so that each reader takes the same configuration as before (`BandRegistration`'s first match need not be the trial table's `CONFIG1` stack). Without a `CONFIG1` stack, `buildTrialTableSLAP2` needs a single match: if the two readers took different files, put back only the one that the registration you rerun uses. Since 15 December the builder takes a path's further configurations and co-registers them with the first: `'AuxRawTifs', {rawConfig2Tif}, 'AuxOutRefTifs', {legacyConfig2Path}`, each output in the position of its raw stack. Write the outputs of configurations that do not go back into the session folder outside `sessionDir`.
- Replacing the TIFFs does not update a processed session: `buildTrialTableSLAP2` copies the stacks into `trial_table.h5`, which `MultiRoiRegistration` reads, and `BandRegistration` reuses `bandRegLookupTable.h5` in the `motion_correction` folder if it exists, even with `overwriteExisting`. Build a new trial table in a new output folder, so that the session folder's `trial_table.h5` is not overwritten: `mkdir(newOut); buildTrialTableSLAP2(sessionDir, newOut);` asks for each epoch's files, and the original table's choices should be made again. The new table can still differ from the original: since November 2026 the builder orders each path's files by the acquisition time and trial number in their names (earlier versions used file modification times) and takes trial times from the FPGA line clock. It still uses file modification times, which are copy times for copied files, to order an epoch whose file names do not give the order (with a warning) and for the trial times when a file lacks FPGA times (with a warning when they look like copy times). Compare the new table's files, trial order and trial times with the original table before reusing anything indexed by trial. `buildTrialTableSLAP2(sessionDir, newOut, true)` puts every file in one epoch without asking; use it only for a table that was made so, because the first DMD1 file then decides whether the whole epoch is cut as continuous or as triggered recordings. Then register on the new table. `BandRegistration` always uses the stack; `MultiRoiRegistration` uses it only with `refStackTemplate` enabled, and otherwise builds its template from the trial's frames. Register with the session's original registration settings, except `refStackTemplate`: it is off by default (`setParams`), so a raster session registered with the defaults gets templates built from its trial frames again and does not use the rebuilt stack; turn it on to register raster trials to the rebuilt stack. It places the trial template in the stack at the raster's rows and columns padded by `maxshift`, and stops with an indexing error where that padded region reaches past the stack's edge, so check that it fits before a rerun. Annotations made on the earlier registration (soma and exclusion ROIs in `annotations.h5`) are in its registered coordinates: check or redraw them on the new registration's mean images rather than copying them over. For Band Scan sessions turn `saveTiffs` on to annotate the new registration, even where the original run had it off: without it `BandRegistration` writes no registered movie and leaves `motion_correction.fn_reg_ds` out of the new table, which `annotateROIs` requires (through `verifyFiles`). Saving the movie does not make a Band Scan registration usable by `SILo`: its trial loader censors motion frames with `recNegErr`, which `BandRegistration` does not write. `BandRegistration` also builds its lookup table from the acquisition plan of each path's first trial and uses it for every trial without checking, so a Band Scan table should hold trials of one acquisition plan only. For reVolt sessions keep `isReVolt` on (the default, off, skips the laser-onset detection and sums both channels for the template) and `refStackTemplate` off: it is not implemented for reVolt imaging, and `MultiRoiRegistration` stops with an error when both are set.

**Extraction speed.** Source extraction solves its subproblems on a pool of worker processes (`params.nWorkers`, 12 by default; SILo's own pool is reused, and a thread pool is used if no process pool starts), and loads the next trial while the previous one is extracted. For SLAP2 data, the loader reads only the lines that sample the superpixels it needs. The activity fits use the Hessian in source space, are rescaled so the solver's first trust region spans the expected step, and precondition their conjugate-gradient steps with the Hessian's diagonal, so within the same iteration limits they come much closer to convergence. On a 16-core workstation (39 SLAP2 trials of about 5600 frames on each of two paths, 128–143 sources per path), extraction took 55–64 s per trial, against 462–550 s per trial before these changes, and the whole SILo run 1 h 51 min instead of 11 h 30 min.

## Epoch and analysis trial

For each experiment we break the data into **epochs** and **analysis trials**.

Epochs are full experimental sessions that can be aligned with each other (same field of view / ROIs). Analysis trials are contiguous subsets (in time) of an epoch; they may not match experimental trial boundaries exactly.

**SLAP2:** analysis trials are the experimental trials when multi-trial acquisition wrote one file per trial. For continuous SLAP2 acquisition, the experiment is split into analysis trials of length 200000 lines (~20 s) to help parallelize processing.

**Non-SLAP2:** the pipeline sets epoch = 1 and treats each selected file as an analysis trial. Those trials must be alignable to one another.

## Pipeline outputs

### Reading H5 outside MATLAB

GIAnT writes H5 from MATLAB. **Dimension tuples in this README match MATLAB `size()`** for each dataset (column-major in memory).

`h5py` and other non-MATLAB readers may assume a row-major order for the data. When reading data using Python or other languages, data axes may need to be permuted to match the axis orders listed here.

### Trial Table
Each experiment processed with GIAnT first gets a trial_table.h5 file that summarizes relevant file locations and analysis trial structures. The `slap2_info` group is only populated for SLAP2 experiments. The `motion_correction` and `source_extraction` groups are populated by downstream pipeline stages and will only be present once those stages have run. The structure of the trial_table is as below (🗄️ file · 📁 group · 🔤 string · 🔢 integer · 📈 numeric · 🖼️ image · ☑️ bool):

```
🗄️ trial_table.h5
 ├ 🔤 datadr
 ├ 🔤 savedr
 ├ 🔤 filename
 ├ 🔢 true_trial_ix
 ├ 🔢 epoch
 ├ ☑️ row_major
 ├ 📁 slap2_info
 |  ├ 📁 ref_stack
 |  |  └ 📁 Path{1,2}
 |  |     ├ 🖼️ IM
 |  |     ├ 🔢 channels
 |  |     ├ 📈 Zs
 |  |     └ 📈 dmdPixel2SampleTransform
 |  ├ 🔢 first_line
 |  ├ 🔢 last_line
 |  ├ 📈 trial_start_time_inferred
 |  └ 📈 trial_end_time_from_pc
 ├ 📁 motion_correction
 |  ├ 🔤 fn_reg_ds
 |  ├ 🔤 fn_adata
 |  ├ 🔤 fn_raw
 |  ├ ☑️ registration_failed
 |  ├ 🔢 first_line_original
 |  └ 📁 align_params
 └ 📁 source_extraction
    ├ 📁 analysis_params
    └ 🔤 fn_raw
```

### Alignment Data
The motion correction scripts save out a H5 file ending in `_ALIGNMENTDATA.h5` that contains the alignment data for each trial. The structure of the alignment data is as below

```
🗄️ <trial_stem>_ALIGNMENTDATA.h5
 ├ ☑️ row_major
 ├ 📈 numChannels
 ├ 📈 frametime
 ├ 📈 alignHz
 ├ 📈 motionDSc
 ├ 📈 motionDSr
 ├ 📈 motionDSz           (BandRegistration always; MultiRoiRegistration when refStackTemplate is enabled)
 ├ 🖼️ meanIM              (StripRegistration and MultiRoiRegistration only; not written by BandRegistration)
 ├ 📈 recNegErr           (StripRegistration and MultiRoiRegistration only; not written by BandRegistration)
 ├ 📈 motionC             (StripRegistration only)
 ├ 📈 motionR             (StripRegistration only)
 ├ 📈 motionZ             (reserved; not written by any current script)
 ├ 📈 brightnessDS        (BandRegistration only)
 ├ 📈 logLikelihoodDS     (BandRegistration only)
 ├ 🔢 DSframes            (SLAP2 only: MultiRoiRegistration and BandRegistration)
 ├ ☑️ registrationFailed  (SLAP2 only: MultiRoiRegistration and BandRegistration)
 └ 📁 slap2               (SLAP2 only)
    ├ 📈 onlineMotionXshift
    ├ 📈 onlineMotionYshift
    ├ 📈 onlineMotionZshift
    ├ 🖼️ varFacDS          (MultiRoiRegistration only)
    ├ 📈 Z_depths          (MultiRoiRegistration only)
    ├ 🔢 cropRow           (MultiRoiRegistration only)
    ├ 🔢 cropCol           (MultiRoiRegistration only)
    ├ 🖼️ viewC             (MultiRoiRegistration only)
    ├ 🖼️ viewR             (MultiRoiRegistration only)
    ├ 🔢 trimRows          (MultiRoiRegistration only)
    ├ 🔢 trimCols          (MultiRoiRegistration only)
    ├ ☑️ unlitMasked       (MultiRoiRegistration only)
    └ 📁 onlineCompensation (MultiRoiRegistration only)
       ├ ☑️ enabled
       ├ 🔢 refOffset       (when enabled)
       ├ 🔢 frameRefX       (when enabled)
       ├ 🔢 frameRefY       (when enabled)
       ├ 🔢 mapping         (when enabled)
       └ 🔢 yLead           (when enabled)
```

### Manual Annotations

In our pipeline, users can manually annotate pixels to exclude from analysis or pixels that correspond to soma, whose signals should be extracted (e.g. single-neuron simultaneous glutamate + calcium imaging). When ROIs are annotated (either in `annotateROIs.m` or `SILo.m`), information about the ROIs are saved in the `annotations.h5` file. The structure of that file is as below

```
🗄️ annotations.h5
 ├ ☑️ row_major
 ├ ☑️ coords_zero_indexed
 ├ 🔢 schema_version (2; absent in older files, which read as 1. See annotationsSchemaVersion.m)
 └ 📁 Path{1,2}
    ├ 🔤 dr
    ├ 🔤 fn
    ├ 🔢 n_rois
    ├ 🖼️ image (postacq_annotations.h5 only; H x W x C image the ROIs were drawn on)
    ├ 📈 alignment_shift_rc (imported post-acquisition annotations only; [row, col] shift applied)
    ├ 📈 alignment_ncc (imported post-acquisition annotations only; correlation of that alignment)
    └ 📁 roi_###
       ├ 🔤 type
       ├ 🔤 label
       ├ 🖼️ mask
       ├ 📈 position (polygon only; nVertices x 2 [y_loc, x_loc] when flagged)
       ├ 📈 center (circle/ellipse; 1 x 2 [y_loc, x_loc] when flagged)
       ├ 📈 semi_axes (ellipse)
       ├ 📈 rotation_angle (ellipse)
       └ 📈 radius (circle)
```

#### Post-acquisition annotations (SLAP2)

Somata are easiest to identify at the rig, right after acquisition. **`postAcquisitionAnnotation(dr)`** opens the ROI GUI on the mean image of one raw acquisition tiff per DMD (the newest one under `dr` is preselected) and saves the ROIs, with the image they were drawn on, to `postacq_annotations.h5` next to those tiffs (same schema as above). The SLAP2 launcher in [openscope-experimental-launcher](https://github.com/AllenNeuralDynamics/openscope-experimental-launcher) can run this automatically when an acquisition ends.

Later, if `annotations.h5` does not exist yet, `annotateROIs` and `SILo` look for `postacq_annotations.h5` under `trialTable.datadr`. For each imaging path, they register its image to the motion-corrected mean image of the longest valid trial, the same image ROIs are drawn on (translation by masked normalized cross-correlation) and shift the ROIs accordingly. The result is written to `annotations.h5`. A path is drawn interactively, as before, if it has no post-acquisition annotations or if registration fails (correlation below 0.6).

**Unattended runs.** GIAnT never opens a GUI when MATLAB runs with `-batch` or `-nodisplay` (e.g. on Code Ocean), or in `SILo` when its `allowAnnotationGUI` parameter is `false`. In that case a path without usable annotations is processed without user ROIs, with a warning, and saved to `annotations.h5` as not annotated (empty `fn`), so a later interactive run annotates just that path. Pipeline functions called without a params struct use their defaults instead of the parameter GUI.

ROIs in `annotations.h5` are in the frame of the registered trial named by `fn`; `SILo` moves them into its cross-trial consensus frame (the trial's alignment offset) before soma exclusion and ROI extraction, so `userROIs` in the experiment summary are in that frame.

To redo the import, delete `annotations.h5`. Post-acquisition files are imported only if their `schema_version` matches the reading GIAnT's, so use GIAnT versions with the same schema at the rig and for analysis (the SLAP2 launcher pins the rig's GIAnT commit).

### Experiment Summary

The final step of the pipeline, source extraction (Source Identification by Activity Localization; SILo), outputs an `experiment_summary.h5` file which contains the extracted sources as well as other useful data about the experiment. The structure of that file is as follows

```
🗄️ experiment_summary.h5
 ├ ☑️ row_major
 ├ 📁 params
 └ 📁 Path{1,2}
    ├ 📈 Z_depths (fastz x 1)
    ├ 📁 sources
    |  ├ 📁 temporal
    |  |  ├ 📈 dF_ls (sources x channels x total frames)
    |  |  ├ 📈 dF_denoised (sources x channels x total frames)
    |  |  ├ 📈 events (sources x channels x total frames)
    |  |  ├ 📈 F0 (sources x channels x total frames)
    |  |  ├ 📈 SNR (sources x 1)
    |  |  ├ 📈 kinetic_score (sources x 1)
    |  |  └ 🔢 kinetic_n_events (sources x 1)
    |  ├ 📁 rejected (sources removed by the kinetics test, when any)
    |  |  ├ 📈 seed_coords (removed x 3 [z_loc, y_loc, x_loc])
    |  |  ├ 📈 kinetic_score (removed x 1)
    |  |  └ 🔢 kinetic_n_events (removed x 1)
    |  └ 📁 spatial
    |     ├ 🖼️ profiles (sources x fastz x rows x cols)
    |     └ 📈 coords (sources x 3 [z_loc, y_loc, x_loc])
    ├ 📁 user_rois
    |  ├ 🔤 labels (rois x 1)
    |  ├ 🖼️ mask (rois x fastz x rows x cols)
    |  ├ 📈 Fsvd (rois x channels x total frames)
    |  └ 📈 F (rois x channels x total frames)
    ├ 📁 visualizations
    |  ├ 🖼️ mean_im (channels x fastz x rows x cols)
    |  ├ 🖼️ act_im (fastz x rows x cols)
    |  └ 🖼️ act_im_peaks (sources x 3 [z_loc, y_loc, x_loc])
    ├ 📁 global
    |  └ 📈 F (channels x total frames)
    └ 📁 frame_info
       ├ 📈 offlineXshifts (total frames x 1)
       ├ 📈 offlineYshifts (total frames x 1)
       ├ 📈 offlineZshifts (total frames x 1)
       ├ 📈 onlineXshifts (total frames x 1)
       ├ 📈 onlineYshifts (total frames x 1)
       ├ 📈 onlineZshifts (total frames x 1)
       ├ 🔢 trial_num_frames (trials x 1)
       ├ 🔢 frame_line_idxs (total frames x 1)
       ├ ☑️ discard_frames (total frames x 1)
       ├ 📈 trial_alignment_affine (trials x 2 x 3)
       └ 📈 trial_alignment_displacement (trials x 2 x rows x cols; patchwise alignment only)
```

A summary file of per-trial data is also saved as `per_trial_summary.h5` for any fields that may vary across analysis trials. The structure of that file is as follows

```
🗄️ per_trial_summary.h5
 ├ ☑️ row_major
 └ 📁 Path{1,2}
    ├ 📁 sources
    |  ├ 📁 temporal
    |  |  └ 📈 per_trial_SNR (trials x sources)
    |  └ 📁 spatial
    |     ├ 🖼️ per_trial_profiles (trials x sources x fastz x rows x cols)
    |     └ 📈 per_trial_coords (trials x sources x 3 [z_loc, y_loc, x_loc])
    └ 📁 visualizations
       ├ 🖼️ per_trial_mean_im (trials x channels x fastz x rows x cols)
       ├ 🖼️ per_trial_act_im (trials x fastz x rows x cols)
       ├ 🖼️ per_trial_act_im_peaks (trials x max_peaks x 3 [z_loc, y_loc, x_loc])
       └ 🔢 per_trial_num_peaks (trials x 1)
```


### Band Registration Lookup Table (intermediate file)

`BandRegistration` builds this file once per experiment under `motion_correction/bandRegLookupTable.h5` and reuses it on subsequent runs.

```
🗄️ bandRegLookupTable.h5
 ├ 🔢 xPre
 ├ 🔢 xPost
 ├ 🔢 yPre
 ├ 🔢 yPost
 ├ ☑️ row_major
 └ 📁 Path{1,2}
    ├ 📈 likelihood_means (Y x X x Z x C x nSP)
    ├ 🔢 allSuperPixelIDs (nSP x 1)
    ├ 🔢 sparseMaskInds (N x 2)
    ├ 🔢 zPre
    ├ 🔢 zPost
    └ 📈 fastZ2RefZ
```

## File Field Descriptions

### `trial_table.h5`

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |
| `datadr` | 1 x 1 | string | Data directory location |
| `savedr` | 1 x 1 | string | Results directory location |
| `filename` | nPaths x total trials | string (ragged) | Relative file name from `datadr` |
| `true_trial_ix` | nPaths x total trials | integer | Trial indices unraveled by epochs |
| `epoch` | nPaths x total trials | integer | Epoch numbers |
| `slap2_info` | — | group | Only saved for SLAP2 experiments |
| `slap2_info/ref_stack/Path{1,2}/IM` | image dims | numeric | Reference stack image |
| `slap2_info/ref_stack/Path{1,2}/channels` | 1 x nChannels | numeric | Color channels |
| `slap2_info/ref_stack/Path{1,2}/Zs` | 1 x nZ | numeric | Z positions |
| `slap2_info/ref_stack/Path{1,2}/dmdPixel2SampleTransform` | 3 x 3 | numeric | Transformation matrix |
| `slap2_info/first_line` | nPaths x total trials | integer | First line of each trial |
| `slap2_info/last_line` | nPaths x total trials | integer | Last line of each trial |
| `slap2_info/trial_start_time_inferred` | 1 x total trials | numeric | Trial start times (MATLAB datenum), from the FPGA line timestamps when the data has them, otherwise inferred from file modification times |
| `slap2_info/trial_end_time_from_pc` | 1 x total trials | numeric | Trial end times (MATLAB datenum), from the FPGA line timestamps when the data has them, otherwise from file modification times. Modification-time-based times are wrong for copied files (e.g. from S3); `buildTrialTableSLAP2` warns when they look like copy times |
| `motion_correction` | — | group | Written by motion correction stage |
| `motion_correction/fn_reg_ds` | nPaths x total trials | string | Registered + downsampled tif filename |
| `motion_correction/fn_adata` | nPaths x total trials | string | Alignment metadata `_ALIGNMENTDATA.h5` filename |
| `motion_correction/fn_raw` | nPaths x total trials | string | Registered raw-resolution file (`StripRegistration` only) |
| `motion_correction/registration_failed` | nPaths x total trials | bool | Whether registration failed |
| `motion_correction/first_line_original` | nPaths x total trials | integer | Original `slap2_info/first_line` before reVolt adjustment |
| `motion_correction/align_params` | — | struct | Alignment parameters used |
| `source_extraction` | — | group | Written by source extraction stage |
| `source_extraction/analysis_params` | — | struct | Analysis parameters used |
| `source_extraction/fn_raw` | nPaths x total trials | string | Raw file source extraction reads from per trial |

### `<trial_stem>_ALIGNMENTDATA.h5`

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |

Top-level fields written by **all three** motion correction scripts: `numChannels`, `frametime`, `alignHz`, `motionDSc`, `motionDSr`. `meanIM` and `recNegErr` are written by `StripRegistration.m` and `MultiRoiRegistration.m` but **not** by `BandRegistration.m`. `motionC`/`motionR` are written only by `StripRegistration.m`; `DSframes`/`registrationFailed` by both SLAP2 scripts (`MultiRoiRegistration.m` and `BandRegistration.m`); `brightnessDS`/`logLikelihoodDS` by `BandRegistration.m` only. The `slap2` group is only populated for SLAP2 experiments.

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `numChannels` | 1 x 1 | integer | Number of channels in the recording |
| `meanIM` | channels x rows x cols | single | Per-channel mean of motion-corrected frames (not written by BandRegistration) |
| `frametime` | 1 x 1 | numeric | Seconds per downsampled frame |
| `alignHz` | 1 x 1 | numeric | Frame rate (Hz) at which alignment was performed |
| `motionDSc` | 1 x nDSframes | numeric | Inferred column shift per downsampled frame |
| `motionDSr` | 1 x nDSframes | numeric | Inferred row shift per downsampled frame |
| `motionDSz` | 1 x nDSframes | numeric | Inferred Z shift per downsampled frame; always written by BandRegistration; written by MultiRoiRegistration only when `refStackTemplate` is enabled; never written by StripRegistration |
| `recNegErr` | 1 x nDSframes | numeric | Per-frame reconstruction error; standard alignment QC metric and used for motion censoring (not written by BandRegistration) |
| `brightnessDS` | nDSframes x channels | numeric | (BandRegistration only) Per-channel brightness/scaling factor at the selected motion shift |
| `logLikelihoodDS` | nDSframes x 1 | numeric | (BandRegistration only) Peak log-likelihood of the motion match per downsampled frame |
| `motionC` | 1 x nFrames | numeric | Column shift upsampled to raw frame rate (`StripRegistration` only) |
| `motionR` | 1 x nFrames | numeric | Row shift upsampled to raw frame rate (`StripRegistration` only) |
| `motionZ` | 1 x nFrames | numeric | (reserved; not written by any current script) Z shift upsampled to raw frame rate |
| `DSframes` | 1 x nDSframes | integer | Line indices of each downsampled frame (SLAP2 only: MultiRoiRegistration and BandRegistration) |
| `registrationFailed` | 1 x 1 | bool | Whether registration failed for this trial (SLAP2 only: MultiRoiRegistration and BandRegistration) |
| `slap2` | — | group | Only saved for SLAP2 experiments |
| `slap2/varFacDS` | rows x cols x nDSframes | numeric | (MultiRoiRegistration only) Variance factor; multiply pixel intensity to get a value proportional to its variance |
| `slap2/Z_depths` | fastz x 1 | numeric | (MultiRoiRegistration only) Imaged Z depths from microscope metadata |
| `slap2/cropRow` | 1 x 1 | integer | (MultiRoiRegistration only) Row offset to add to ROIs to index into original recording |
| `slap2/cropCol` | 1 x 1 | integer | (MultiRoiRegistration only) Column offset to add to ROIs to index into original recording |
| `slap2/viewC` | (rows+2·maxshift) x (cols+2·maxshift) | numeric | (MultiRoiRegistration only) Column interpolation grid for remapping into saved tiff space |
| `slap2/viewR` | (rows+2·maxshift) x (cols+2·maxshift) | numeric | (MultiRoiRegistration only) Row interpolation grid for remapping into saved tiff space |
| `slap2/trimRows` | 1 x nTrimRows | integer | (MultiRoiRegistration only) Row indices used to remap images from the datafile into saved tiff space |
| `slap2/trimCols` | 1 x nTrimCols | integer | (MultiRoiRegistration only) Column indices used to remap images from the datafile into saved tiff space |
| `slap2/onlineMotionXshift` | 1 x nDSframes | numeric | Online motion-correction X shift from the microscope |
| `slap2/onlineMotionYshift` | 1 x nDSframes | numeric | Online motion-correction Y shift from the microscope |
| `slap2/onlineMotionZshift` | 1 x nDSframes | numeric | Online motion-correction Z shift from the microscope |
| `slap2/unlitMasked` | 1 x 1 | bool | (MultiRoiRegistration only) Whether the frames left out the samples taken behind the DMD curtain (raster frames from line data; see `slap2FrameSums`). Missing in files registered before this was introduced, whose frames kept them |
| `slap2/onlineCompensation/enabled` | 1 x 1 | bool | (MultiRoiRegistration only) Whether registration undid the online motion correction line by line (`compensateOnline`). The fields below are written only when it did |
| `slap2/onlineCompensation/frameRefX`, `frameRefY` | 1 x nDSframes | integer | Each DS frame's own online offset (kernel-weighted mean over its lines, rounded). Every line of the frame was moved by its online offset relative to this, so the frame is in the DMD coordinates of the uncompensated frame without mixing offsets, and `motionDSr`/`motionDSc` keep their meaning |
| `slap2/onlineCompensation/refOffset` | 1 x 2 | integer | Reference offset [x y] (the trial's median). The continuous tissue motion relative to this offset's frame is `motionDS` + `mapping` · ([`frameRefX`; `frameRefY`] − `refOffset`′) |
| `slap2/onlineCompensation/mapping` | 2 x 2 | numeric | Maps an offset difference [dx; dy] to the [row; col] displacement of a line's samples (`[0 1; 1 0]`: rows follow y, columns follow x) |
| `slap2/onlineCompensation/yLead` | 1 x 2 | integer | Lines by which a new y offset reaches the DMD before the header records it: when x is unchanged, and when x changes too (see `getLineOnlineOffsets`) |

### `bandRegLookupTable.h5`

`BandRegistration` writes this cached lookup table to `motion_correction/` on the first run and loads it on later runs. XY search limits (`xPre`, `yPre`, etc.) are shared across paths; per-path superpixel and reference-stack data live under `Path{n}` (one group per DMD, in trial-table path order). `Y`, `X`, and `Z` are the row, column, and reference-stack Z dimensions of the motion search cube (`yPre + yPost + 1`, etc.).

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |
| `xPre` | 1 x 1 | numeric | Maximum column shift searched **before** the reference position (pixels); equals `align_params.maxshiftXY` |
| `xPost` | 1 x 1 | numeric | Maximum column shift searched **after** the reference position (pixels); equals `align_params.maxshiftXY` |
| `yPre` | 1 x 1 | numeric | Maximum row shift searched **before** the reference position (pixels); equals `align_params.maxshiftXY` |
| `yPost` | 1 x 1 | numeric | Maximum row shift searched **after** the reference position (pixels); equals `align_params.maxshiftXY` |
| `Path{n}` | — | group | One group per imaging path (DMD) |
| `Path{n}/likelihood_means` | Y x X x Z x C x nSP | single | Precomputed expected superpixel mean intensity in the padded reference stack at each displacement in the search cube, per channel and superpixel; used as the template for Poisson or correlation motion inference |
| `Path{n}/allSuperPixelIDs` | nSP x 1 | numeric | Unique superpixel keys for this path: `superPixIdx * 100 + zIdx` (integration-mode pixels only when `integrationOnly` is true) |
| `Path{n}/sparseMaskInds` | N x 2 | numeric | Sparse ROI definition: column 1 = linear DMD pixel index (`rows x cols x numFastZs` layout); column 2 = superpixel index (1 … nSP) |
| `Path{n}/zPre` | 1 x 1 | numeric | Maximum reference-stack Z shift searched **before** the matched plane (planes); capped by `align_params.maxshiftZ` and available reference Z planes |
| `Path{n}/zPost` | 1 x 1 | numeric | Maximum reference-stack Z shift searched **after** the matched plane (planes); capped similarly to `zPre` |
| `Path{n}/fastZ2RefZ` | numFastZs x 1 | numeric | Maps each imaged fast-Z index to the nearest reference-stack Z plane index (used when sampling `likelihood_means`) |

### `annotations.h5`

`annotations.h5` is written by `annotateROIs.m` and by `SILo.m` (when `drawUserRois=true`).  
String fields are stored as UTF-16 code units (`uint16`) for robust MATLAB/Python compatibility.

**Indexing conventions.** New files set `/coords_zero_indexed` to `1` and store `position`/`center` as **0-indexed `[y_loc, x_loc]`** (row, column), matching image axis order. Legacy files without this flag use MATLAB `images.roi` convention: **1-indexed `[x, y]`** (column, row).

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |
| `coords_zero_indexed` | 1 x 1 | uint8 | When `1`, `position`/`center` are 0-indexed `[y_loc, x_loc]`; when absent or `0`, legacy 1-indexed `[x, y]` |
| `Path{n}` | — | group | One group per imaging path in trial-table order |
| `Path{n}/dr` | 1 x nChars | uint16 | Motion-correction directory used while drawing these ROIs |
| `Path{n}/fn` | 1 x nChars | uint16 | Trial stem used when displaying ROI GUI |
| `Path{n}/n_rois` | 1 x 1 | uint32 | Number of saved ROI entries for this path |
| `Path{n}/roi_###/type` | 1 x nChars | uint16 | ROI geometry type: `polygon`, `circle`, or `ellipse` |
| `Path{n}/roi_###/label` | 1 x nChars | uint16 | User label (e.g., `SOMA`) |
| `Path{n}/roi_###/mask` | rows x cols | uint8 | Binary ROI mask in image coordinates (1 = included pixel) |
| `Path{n}/roi_###/position` | nVertices x 2 | double | Polygon vertices `[y_loc, x_loc]` when `coords_zero_indexed=1`, else legacy `[x, y]` |
| `Path{n}/roi_###/center` | 1 x 2 | double | Circle/ellipse center `[y_loc, x_loc]` when `coords_zero_indexed=1`, else legacy `[x, y]` |
| `Path{n}/roi_###/semi_axes` | 1 x 2 | double | Ellipse semi-axes lengths (ellipse only) |
| `Path{n}/roi_###/rotation_angle` | 1 x 1 | double | Ellipse rotation angle in degrees (ellipse only) |
| `Path{n}/roi_###/radius` | 1 x 1 | double | Circle radius (circle only) |

### `experiment_summary.h5`

`SILo.m` writes `experiment_summary.h5` in `source_extraction/`. Dimensions use one `total frames` axis for all trials from that path stitched in time.

**Indexing conventions.** Pixel/plane coordinates in `sources/spatial/coords` and related peak/coordinate fields are written in **0-indexed (HDF5/Python)** convention as `[z_loc, y_loc, x_loc]`, matching image axis order (`fastz`, rows, cols). `z_loc` is the 0-based index into the `fastz` axis of `profiles`; `y_loc`/`x_loc` are row/column centroids in `[0, dim-1]`. A few fields are kept **1-indexed** to retain SLAP2 data conventions.

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |
| `params` | — | struct | Analysis parameters (`SILo` `params` struct). `params/activityChannel` is **1-indexed** into the recording's `numChannels` channels — use it to pick the glutamate channel from any `channels x …` dataset in this file (e.g., `global/F`, `sources/temporal/dF_ls`) |
| `Path{n}` | — | group | One group per imaging path |
| `Path{n}/Z_depths` | fastz x 1 | numeric | Z depths per imaging plane (SLAP2 only) |
| `Path{n}/frame_info` | — | group | Trial and frame bookkeeping for stitched time series |
| `Path{n}/frame_info/offlineXshifts` | total frames x 1 | numeric | Offline registration X shift per frame |
| `Path{n}/frame_info/offlineYshifts` | total frames x 1 | numeric | Offline registration Y shift per frame |
| `Path{n}/frame_info/offlineZshifts` | total frames x 1 | numeric | (optional) Offline registration Z shift per frame; written only when 3D alignment was performed |
| `Path{n}/frame_info/onlineXshifts` | total frames x 1 | numeric | (SLAP2 only) online X shift per frame |
| `Path{n}/frame_info/onlineYshifts` | total frames x 1 | numeric | (SLAP2 only) online Y shift per frame |
| `Path{n}/frame_info/onlineZshifts` | total frames x 1 | numeric | (SLAP2 only) online Z shift per frame |
| `Path{n}/frame_info/trial_num_frames` | trials x 1 | integer | Number of frames contributed by each analysis trial |
| `Path{n}/frame_info/frame_line_idxs` | total frames x 1 | integer | Raw line (SLAP2) or frame (other microscopes) index for each frame in the stitched series. **1-indexed** to keep SLAP2 line indexing convention |
| `Path{n}/frame_info/discard_frames` | total frames x 1 | bool or uint8 | Frame excluded from analysis (e.g., motion censoring) |
| `Path{n}/frame_info/trial_alignment_affine` | trials x 2 x 3 | numeric | Per-trial affine map `A` from the common (across-trial aligned) frame to that trial's registered image, in **0-indexed** pixels: `[row; col]_trial = A(:, 1:2) * [row; col] + A(:, 3)`. A shift for `'rigid'` alignment; for `'patchwise'`, only the plane (affine) part of the map, whose full form is `trial_alignment_displacement`. NaN for trials that were not aligned. See [Aligning trials](#aligning-trials) |
| `Path{n}/frame_info/trial_alignment_displacement` | trials x 2 x rows x cols | numeric | (`'patchwise'` alignment only) Per-trial map from the common frame to that trial's registered image as a displacement field: common-frame pixel `[row; col]` is read from the trial's image at `[row; col] + displacement(trial, :, row, col)` (the same in 0- and 1-indexed pixels). NaN for trials that were not aligned. See [Aligning trials](#aligning-trials) |
| `Path{n}/visualizations` | — | group | Static images for QC and publication |
| `Path{n}/visualizations/mean_im` | channels x fastz x rows x cols | numeric | Mean registered image per channel / Z slice |
| `Path{n}/visualizations/act_im` | fastz x rows x cols | numeric | Activity / localization summary image (single contrast) |
| `Path{n}/visualizations/act_im_peaks` | sources x 3 | numeric | Activity image peak locations used to seed matrix factorization `[z_loc, y_loc, x_loc]`, **0-indexed**; from `exptSummary.sources` row/column coordinates, `z_loc` fixed at `0` |
| `Path{n}/global` | — | group | Whole-field signals |
| `Path{n}/global/F` | channels x total frames | numeric | Fluorescence traces over the field (one column per channel) |
| `Path{n}/user_rois` | — | group | Traces from manually drawn ROIs (when present) |
| `Path{n}/user_rois/labels` | rois x 1 | string | User-defined ROI labels |
| `Path{n}/user_rois/mask` | rois x fastz x rows x cols | uint8 or bool | Stacked binary masks for each user ROI |
| `Path{n}/user_rois/Fsvd` | rois x channels x total frames | numeric | ROI signals after SVD / projection step (if used) |
| `Path{n}/user_rois/F` | rois x channels x total frames | numeric | Raw or baseline-corrected ROI fluorescence |
| `Path{n}/sources` | — | group | SILo-detected sources |
| `Path{n}/sources/spatial` | — | group | Spatial fingerprints and locations |
| `Path{n}/sources/spatial/profiles` | sources x fastz x rows x cols | numeric | Spatial component / pixel weights per source, averaged across trials with footprints |
| `Path{n}/sources/spatial/coords` | sources x 3 | numeric | Source centers per row: `[z_loc, y_loc, x_loc]`, **0-indexed**, computed as the footprint-weighted centroid of the averaged `profiles` |
| `Path{n}/sources/temporal` | — | group | Frame-by-frame source activity |
| `Path{n}/sources/temporal/dF_ls` | sources x channels x total frames | numeric | Least-squares ΔF (absolute or scaled) |
| `Path{n}/sources/temporal/dF_denoised` | sources x channels x total frames | numeric | Denoised ΔF |
| `Path{n}/sources/temporal/events` | sources x channels x total frames | numeric | Deconvolved source events |
| `Path{n}/sources/temporal/F0` | sources x channels x total frames | numeric | Baseline estimate used for normalization |
| `Path{n}/sources/temporal/SNR` | sources x 1 | numeric | (optional) Signal-to-noise ratio metric; only written when extraction emits per-source SNR |
| `Path{n}/sources/temporal/kinetic_score` | sources x 1 | numeric | Transient kinetics of each source (`sourceKinetics`): its strongest transients' average one decay time constant (`params.tau_s`) after the peak, relative to the peak, divided by the indicator's exp(−1). About 1 for the indicator's kinetics, about 0 for one-frame transients; NaN with fewer than 5 transients, or when `params.tau_s` rounds to fewer than 3 frames at `analyzeHz`. See [Source kinetics](#seeding-sources) |
| `Path{n}/sources/temporal/kinetic_n_events` | sources x 1 | integer | Number of transients averaged for `kinetic_score` |
| `Path{n}/sources/rejected` | — | group | Sources removed because `kinetic_score` was below `params.minKineticScore`; written only when any were removed, and the only group under `sources` when all were. They were fitted together with the saved sources, so the saved sources' traces are those of the joint fit |
| `Path{n}/sources/rejected/seed_coords` | removed x 3 | numeric | Seed positions `[z_loc, y_loc, x_loc]`, **0-indexed**, as `visualizations/act_im_peaks` |
| `Path{n}/sources/rejected/kinetic_score` | removed x 1 | numeric | Their `kinetic_score` |
| `Path{n}/sources/rejected/kinetic_n_events` | removed x 1 | integer | Their `kinetic_n_events` |

### `per_trial_summary.h5`

`SILo.m` writes `per_trial_summary.h5` alongside `experiment_summary.h5` in `source_extraction/`. The trial axis matches `trial_table.h5` (all analysis trials); trials without alignment or source-extraction data are left as NaN in the corresponding slices.

**Indexing conventions.** Same as `experiment_summary.h5`: coordinate fields use **0-indexed** `[z_loc, y_loc, x_loc]` (image axis order: `fastz`, rows, cols); `z_loc` is the 0-based `fastz` index, currently always `0`.

| Field | Size | Data type | Description |
| --- | --- | --- | --- |
| `row_major` | 1 x 1 | uint8 | Layout flag: `1` = row-major (README sizes match h5py `shape`); `0` = column-major (MATLAB `size()`). **If absent, assume column-major (`0`).** |
| `Path{n}` | — | group | One group per imaging path |
| `Path{n}/visualizations` | — | group | Per-trial static images for QC |
| `Path{n}/visualizations/per_trial_mean_im` | trials x channels x fastz x rows x cols | numeric | Trial-aligned mean registered image per channel / Z slice |
| `Path{n}/visualizations/per_trial_act_im` | trials x fastz x rows x cols | numeric | Trial-aligned activity / localization summary image |
| `Path{n}/visualizations/per_trial_act_im_peaks` | trials x max_peaks x 3 | numeric | Per-trial detected peak locations `[z_loc, y_loc, x_loc]`, **0-indexed**, NaN-padded when a trial has fewer than `max_peaks`; from `exptSummary.peaks`, mapped from each trial's registered image into the common frame (see [Aligning trials](#aligning-trials)) |
| `Path{n}/visualizations/per_trial_num_peaks` | trials x 1 | integer | Number of valid peaks per trial; use to slice `per_trial_act_im_peaks` without scanning for NaNs |
| `Path{n}/sources` | — | group | Per-trial SILo source data (when sources were extracted) |
| `Path{n}/sources/spatial` | — | group | Per-trial spatial fingerprints and locations |
| `Path{n}/sources/spatial/per_trial_profiles` | trials x sources x fastz x rows x cols | numeric | Spatial component / pixel weights per source per trial |
| `Path{n}/sources/spatial/per_trial_coords` | trials x sources x 3 | numeric | Source centers per trial: `[z_loc, y_loc, x_loc]`, **0-indexed** (same convention as `experiment_summary.h5` `coords`) |
| `Path{n}/sources/temporal` | — | group | Per-trial source metrics |
| `Path{n}/sources/temporal/per_trial_SNR` | trials x sources | numeric | Per-source SNR for each analysis trial |

#### Aligning trials

Motion correction registers each trial's frames to that trial's own template, with one rigid shift per frame. SILo then brings all trials into one common frame before it finds and extracts sources. Each trial's mean image is first aligned to a consensus template with a rigid shift, and trials that align poorly are left out.

Trial mean images also differ by small deformations that track motion: stretches of a few tenths of a pixel per 100 pixels (up to about a pixel at the edges of the field), and local bends of a few tenths of a pixel. A shift per trial leaves these in place. `params.interTrialAlignment` sets how the valid trials' alignment is refined:

- **`'rigid'` (default)** keeps one shift per trial.
- **`'affine'`** fits one affine map per trial.
- **`'patchwise'`** fits each trial a smooth displacement field, set by its values at the centres of patches of imaged pixels.
  - The patches are k-means clusters of the coordinates of the pixels imaged in at least half the trials, with about `params.alignPatchPx` (default 1500) imaged pixels each. Clusters with fewer than half that are merged into their neighbours. The default is large enough that no single spine dominates a patch, so the field can't stretch or shrink an individual spine.
  - Between centres, the field is the plane (affine) fit through all the centre displacements, plus a Gaussian-weighted blend of each centre's departure from that plane. An affine deformation is reproduced exactly.
  - All of a trial's centre displacements are fit jointly, with a gain and offset per patch and robust weights, so a spine changing brightness doesn't pull the field.
  - Each trial's two halves (alternating 0.5 s blocks of frames) are also fit separately. Their disagreement gives the noise of each patch's departure from the plane, and departures are shrunk toward the plane by how far they stand above that noise.

Both refinements are groupwise: the template is the mean of the trials warped into the common frame, each trial is refit to it, and the template is rebuilt, over a few rounds. The trials' mean deformation is removed, so the common frame keeps their average geometry. On a 780125 session (10 trials), the activity channel's leftover shifts, measured on held-out halves of the trials, were about 0.12 px after affine alignment and 0.08–0.09 px after patchwise alignment with 500 px patches.

Everything per trial is then in the common frame: `per_trial_mean_im`, `per_trial_act_im`, the per-trial peaks, and the raw data that source extraction samples (each pixel is read at its trial's mapped position plus the frame's rigid motion). The maps are saved as `frame_info/trial_alignment_affine` and, for `'patchwise'`, `frame_info/trial_alignment_displacement`. With a refined alignment, `frame_info/offline{X,Y}shifts` add each trial's displacement at the image centre to the per-frame motion. User ROIs are mapped into the common frame through the full map of the trial they were annotated on (or, for post-acquisition annotations, registered to).

#### Seeding sources

`params.peakMethod` sets how SILo seeds sources before extracting them.

- **`'getActImPeaks'` (default)** takes the maxima of `act_im` (the mean of the valid trials' aligned activity images, minus a local median) above `params.peakth` (robust z; default 3 for SLAP2, 8 otherwise). It fits them jointly with Gaussians, adds peaks where the residual still exceeds the threshold, and drops fitted peaks that are too small. Because the fit adds a peak wherever a blob is not Gaussian, it can split one elongated or large source into seeds at its edges, with none at its centre.
- **`'wmf'`** (`findSourcesWMF`) works from the trials' aligned activity images (`per_trial_act_im`). It needs at least 4 trials; with fewer, SILo seeds with `'getActImPeaks'`.
  1. Each trial's image, minus its local median, is z-scored, and the trials' mean is z-scored again.
  2. This combined image goes through a whitened matched filter: the detection statistic for a source of the empirical shape in noise of the empirical autocorrelation.
     - The shape is the average of patches around strong, isolated maxima, so it keeps its own widths along rows and columns. With too few isolated maxima, it is a Gaussian with the row and column widths of the strongest maxima.
     - The autocorrelation is measured away from activity, and carries the correlation of the noise along scan lines.
  3. Maxima above `params.wmfPeakth` are candidate seeds, except those in soma ROIs or active in fewer than 2 trials, so these cannot absorb a neighbour. A candidate within 6 px of a stronger one is merged into it unless the filtered image dips by `params.wmfDip` between them, both for all trials and for each half of the trials. So two sources are kept apart only where they are resolved reproducibly.
  4. Deblending fits the combined image with one copy of the source shape per seed, each with its own amplitude and subpixel position. Where the filtered residual near a seed still peaks above `params.wmfDeblendth`, and above `params.wmfDeblendth`/√2 in each half of the trials, a seed is added and the fit repeated. This separates sources too close together to show a dip. A source much longer than the others can also get a second seed along it.
  5. Each seed sits at its fitted position, and must be active in at least 2 trials.

  `params.wmfDeblendth` (default 8) is set apart from `params.wmfPeakth` (default 3 for SLAP2, 5 otherwise):
  - At 5, deblending added 53 and 66 seeds on the session below, against 17 and 11 at 8. On one path, half of the close pairs it left were brighter between the two seeds than at them in held-out trials, as they would be if one source were split in two (24% for `'getActImPeaks'`).
  - Deblending at 8 doesn't depend on the detection threshold. In windows of 7 trials, with `params.wmfPeakth` at 3, 4 or 5, it added 8–13 seeds per window and left 2–3 close pairs, and the share of seeds that reproduced in the held-out trials didn't change.

On a 39-trial SLAP2 session with two imaging paths (at the earlier thresholds, `params.peakth` 8 and `params.wmfPeakth` 5):

- **Fewer near-duplicate seeds.** `'wmf'` left 16 and 10 seeds with another seed closer than 3 px, against 59 and 43 for `'getActImPeaks'`.
- **More reproducible seeds.** In cross-validation over halves of the trials (10 splits), more of the seeds found on one half were found again on the other: 145 vs 106 and 148 vs 85 per path.
- **Better centred.** Seeds sat closer to the other half's activity peaks: 0.26–0.34 px vs 0.40–0.42 px.
- **More seeds overall:** 194 and 184 vs 150 and 134, so the overall agreement between halves (Dice) is similar, 0.80–0.82 vs 0.77–0.82.
- **Few trials.** In windows of 7 trials, `'wmf'` found 164 and 173 seeds per window, against 99 and 84. Of these, 91% and 99% were present in the other 32 trials more often than 99% of background locations, against 98% and 100%.

**Peak thresholds.** Left empty, `params.peakth` and `params.wmfPeakth` are both 3 for SLAP2 data, and 8 and 5 for other recordings. The SLAP2 values come from 4 sessions trimmed to 180 s (7–10 trials, 2 paths each) ([#42](https://github.com/AllenNeuralDynamics/GIAnT-MATLAB/issues/42)). Flipping the sign of each trial's deviation from the trials' mean at random keeps the noise of the mean but removes what is consistent across trials. So the maxima of such images, away from real sources, estimate how many seeds noise alone gives at each threshold.
- **`'getActImPeaks'`:** at 3, the estimated false-discovery rate was at most 10% on all 8 paths. 8 is about 9–12 noise SDs here, and gave 5–31 sources per path on 3 of the 4 sessions. On 2 sessions, 3 gave 3–9 times as many sources as 8, at least 75% of them with SNR above 5. Near 3, 6–46% of seeds have another seed within 3 px.
- **`'wmf'`:** at 3, the rate was at most 2.8% on all 8 paths, with online-motion compensation or without it, through WMF's own filter and per-trial activity test. 3 gave 1.2–2 times as many seeds as 5, and at most 6% of them had another seed within 3 px. Below 3, seeds increased only 2–6% while the rate doubled.

Neither estimate sees artifacts that repeat in every trial, and at these thresholds many SLAP2 sources are of that kind (see Source kinetics). Non-SLAP2 recordings were not tested.

**Source kinetics.** On SLAP2 data, many sources seeded near 3 are not glutamate signals. On one session (780125, 180 s, 7 trials), sources near the soma and in ROIs without large activity-image peaks had transients that decayed much faster than iGluSnFR4f allows. Averaged over each source's strongest transients, 1–10% of the peak remained 25 ms later, against about 35% expected from the indicator's 24 ms decay and 28–34% in ROIs with strong activity. These sources were about 5 times dimmer, and their transients were not tied to motion, to online offset switches, to the trial timing or to each other within an ROI. Simulated Gaussian or Poisson noise gives almost none of them. The activity image cannot reject them, because it is computed at `alignHz` (80 Hz), where the decay spans less than two frames, and a source's seed z-score does not separate them from sources with the indicator's kinetics: at a seed threshold of 8, 66% of one path's suspect sources would remain.

After extraction, `sourceKinetics` therefore scores each source's kinetics from its least-squares trace at `analyzeHz` (`sources/temporal/kinetic_score`), and sources below `params.minKineticScore` are removed (default 0.2 for SLAP2, 0, keeping every source, for other recordings). Sources with fewer than 5 transients cannot be scored and are kept. On that session the scores fell into two groups, near 0 and near 1, and at 0.2 the test removed:

| seeding | removed, Path1 | removed, Path2 |
|---|---|---|
| `'getActImPeaks'`, `params.peakth` 8 | 0 of 106 | 15 of 74 |
| `'getActImPeaks'`, `params.peakth` 3 | 57 of 326 | 182 of 353 |
| `'wmf'`, `params.wmfPeakth` 5 | 24 of 137 | 78 of 159 |
| `'wmf'`, `params.wmfPeakth` 3 | 77 of 236 | 108 of 219 |

At thresholds of 3, the test kept 87–100% of the sources in ROIs with strong activity and 31–61% of those in the others. At 3, `'getActImPeaks'` kept 269 and 171 sources, against 106 and 59 at 8. On three other sessions it removed 0–7 sources per path (of 33–83). On two of them the scores did not fall into groups: sources whose transients were mostly fast lay along the same dendrites as sources with the indicator's kinetics, and a cutoff of 0.4 would have removed 9–27% of each path's sources, some of which carried indicator-like transients as well. Below 0.2, almost all of a source's transients are fast. Weak sources are scored with less certainty: in simulations of transients with the indicator's kinetics at 1 Hz in Poisson noise, the median score was 0.57, and 0.3% scored below 0.2 (14% below 0.4). The score assumes that `params.tau_s` is the indicator's decay time constant. In simulations of SLAP2 traces at 200 Hz (7 trials, 180 s, noise smoothed over 4 frames as in the recordings), sources with the indicator's kinetics scored 0.73–1.2 for decay constants from 12.5 to 500 ms, and none scored below 0.2. Sources with only one-frame transients scored about 0 whenever they were scored, but the event filter, matched to the indicator, detects them less well as the decay lengthens: 94% of them were scored at 200 ms, 43% at 300 ms and 2% at 500 ms, and unscored sources are kept. Below 12.5 ms (3 frames, rounded) the test is off, because the smoothing leaves one-frame transients 2 frames past their peak. At 1 s, few sources of either kind had enough separable transients to be scored. The test has not been validated on non-SLAP2 recordings. Building the kinetics into the activity image itself is planned for GIAnT-Python ([#49](https://github.com/AllenNeuralDynamics/GIAnT-MATLAB/issues/49)).

## Citation

If you use GIAnT, please cite:

> Xie, M. E., Friedrich, J., Wirsching, E., Shibu, C. J., Seyedolmohadesin, M., Ouellette, N., Wang, T., Svoboda, K., Charles, A. S., & Podgorski, K. (2026). *GIAnT: a Glutamate Imaging Analysis Toolbox*. bioRxiv. https://doi.org/10.64898/2026.08.07.743580

For SLAP2 recordings, please also cite the microscope:

> Xie, M. E., Seyedolmohadesin, M., He, M., Li, L., Hao, Y. A., Flickinger, D., Gibiser, R., King, J., Driessen, K., Park, J., Peene, R. C., Loeffler, H., Nguyen, K., Tom, M., Williford, A., Swapp, J., Tononi, G., Cirelli, C., Lin, M. Z., Kimmel, B. E., Glaser, J., Golub, M. D., Charles, A. S., Svoboda, K., Jaindl, G., & Podgorski, K. (2026). *Measuring neuronal input-output operations in vivo with random access projection microscopy*. bioRxiv. https://doi.org/10.64898/2026.11.05.764682

Machine-readable citation metadata is in [`CITATION.cff`](CITATION.cff).

