# ml_simulation_classification example

This example classifies an existing simulation using a previously trained machine learning classifier. No dataset generation or model training is performed. All classifier parameters use their standard values, except for `include_Moments`, which must match the model used.

The simulation is classified at every consecutive timestep using the specified downsample factor. Classified VTK files are written to the data and plic subdirectories of the current working directory.

The input is set in `classify_simulation_input.txt`. Replace the paths with the correct ones on your filesystem. The format is:

```text
model_path
simulation_directory
downsample_factor
include_Moments
```

The simulation directory must contain `data` and `plic` subdirectories with matching `data.000001.vtr`, `plic.000001.vtu`, etc. files.

Set `include_Moments` to `0` for volume fractions, `1` for volume fractions and first moments, or `2` to additionally include second moments. The trained model must use the corresponding input layout and standard network architecture.

Run the executable with the text-file path as its optional argument:

```bash
./ml_simulation_classification /path/to/classify_simulation_input.txt
```

Without an argument, the example reads `classify_simulation_input.txt` from the current working directory. Relative paths in the input file are also interpreted relative to the current working directory.