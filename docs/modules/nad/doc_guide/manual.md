# Manual {#manu}

- [Models](models.md)
- [Solvers](solvers.md)
- [Nonadiabatic Dynamics](examples/nonadiabatic.md)
- [Ab Initio Calculation](abinitio.md)
- [QM/MM](qmmm.md)

[TOC]

## Basic Usage

Choose the executable for the task. The [NAD build](../../../../src/nad/CMakeLists.txt) places all six programs in the build directory and installs them under `bin/`.

| Task | Serial | MPI |
| --- | --- | --- |
| Sample initial conditions and propagate | `psinad` | `psinad_mpi` |
| Sample initial conditions only | `psisamp` | `psisamp_mpi` |
| Run the selected solver without a separate sampling stage | `psidyn` | `psidyn_mpi` |

After [building NAD](installation.md), run the [FMO input](../../../../tests/nad/resume_mode/fmo/param_seed.json) from the repository root with a new output directory.

```sh
./build/psinad -p tests/nad/resume_mode/fmo/param_seed.json -d fmo-run
```

For MPI, follow the [two-rank example](../doc_develop/runbooks/validation.md#kernel-and-mpi-checks). Launching the serial binary with `mpiexec` starts independent copies that can write to the same files. The MPI programs also prepare output before MPI initialization. Pre-create an empty directory and use `-w` to avoid simultaneous directory creation. Review the [limits on sampling and reductions](../doc_design/overview.md#mpi-and-trajectory-state) before interpreting the results.

## Inputs

The [psinad entry point](../../../../src/nad/cpprun/psinad.cpp) reads `model.name` and `solver.name` from nested objects. In the FMO example these select `SystemBath` and `NAD`. The `record` array specifies the output rule and file name. See [model inputs](models.md), [solver settings](solvers.md) and the [command-line definitions](../../../../src/nad/cpprun/defined_gflags.cpp).

```sh
./build/psinad --help
```

## Outputs

For this input, inspect `fmo-run/input.json` for the parameters after command-line processing and `fmo-run/FMO_NAFTW1.dat` for the population record. The final dataset `fmo-run/record-dump0-200.ds` is used in the restart example.

## Restart

The serial `psinad` program always samples before propagation and rejects `:resume`, `:continue` and `:restart` loads. The [serial FMO restart test](../doc_develop/runbooks/validation.md#fmo-restart) runs `psidyn` with `-load=seed/record-dump0-200.ds:resume` and a longer end time. It compares the resumed population table with an uninterrupted run and checks rejection of an incompatible time grid or a missing record key. This check covers the supplied fixed-step case only.

## Legacy psnd examples

The remaining examples document the former `psnd` interface. They use handler-based dispatch, string-valued models and solvers, and `result` rules. The current executables select their task as shown [above](#basic-usage). Use the [FMO example](../../../../tests/nad/resume_mode/fmo/param_seed.json) when adapting an older input.

### Historical command-line help

```
psnd: Kernel Integrated Dynamics Simulator

  -backup_time : double
      Specifies the timestep for backup (/1h)
      default: -1
  -d : string
      Specifies the output directory
      default: "default"
  -dump : string
      Specifies the dataset file to dump
      default: ""
  -handler : string
      Specifies the handler type
      [parallel | single | single_mpi | sampling | help | help_param |
      help_dataset ]
      default: "parallel"
  -load : string
      Specifies the dataset file to load
      default: ""
  -p : string
      paramemter inputs
      default: "param.json"
  -timing : bool
      Enables profiling for time costs
      default: false
  -w : bool
      rewrite output
      default: false
```

These flags offer precise control over simulation parameters and behavior, giving users enhanced flexibility and customization options. Some flags correspond to keywords in the JSON configuration file, governing simulation behavior. These keywords can be manipulated using command-line arguments. Notably, when both command-line arguments and JSON file values are provided, the command-line arguments take precedence. The correspondence between flags and keywords in the JSON configuration file is as follows:

|   Keyword     |   Type        |   Default     |   Command-line Arguments  |   Meaning                                 |
|:--------------|:--------------|:--------------|:--------------------------|:------------------------------------------|
|   handler     |   `string`    |   "parallel"  |   `-handler=...`          |   Specifies the handler type              |
|   directory   |   `string`    |   "default"   |   `-d=...`                |   Specifies the output directory          |
|   load        |   `string`    |   ""          |   `-load=...`             |   Specifies the dataset file to load      |
|   dump        |   `string`    |   ""          |   `-dump=...`             |   Specifies the dataset file to dump      |
|   backup_time |   `float`     |   -1          |   `-backup_time=...`      |   Specifies the timestep for backup (/1h) |
|   timing      |   `bool`      |   false       |   `-timing`               |   Enables profiling for time costs        |

 
Among the keywords (or gflags), one of the most crucial is the `handler` for the C++ frontend, which accepts the following possible values:

|   Type        |   Meaning                                                                                             |
|:--------------|:------------------------------------------------------------------------------------------------------|
|   parallel    |   Executes parallel independent Monte Carlo simulations (supports MPI) \[default\]                    |
|   single      |   Runs a single calculation only (MPI not supported)                                                  |
|   single_mpi  |   Runs a single calculation with MPI support, often used for complex force fields                     |
|   sampling    |   Performs initial sampling code without further kernel execution (MPI supported)                     |
|   help        |   Provides guidelines for models and solvers                                                          |
|   help_param  |   Offers comprehensive guidance for full parameter inputs of models/solvers, with detailed examples   |
|   help_dataset|   Provides guidance on accessible variables defined in the dataset                                    |


However, you are also required to configure your parameter file like param.json, specifying models, solvers, and other settings. If you're unsure about psnd capabilities and how to write param.json, you can use the following command:
```sh
./psinad -handler help
```
This command displays all possible models and solvers, along with their combinations. From this list, you can select the configurations needed for your simulation. For instance, if you find the LVCM model and NaF dynamics solver compatible and suitable, you can prepare your initial parameter JSON file as shown below:

```txt
{
    // This is a comment line enabled by psnd (not native in JSON!)
    "handler": "parallel",
    "model": "LVCM",
    "solver": "NaF"
}
```
Based on this file, you'll also need to add details to the model_param and solver_param fields to instruct psnd on how to set up the parameters of your models and solvers. However, you can rely on an automatic way to generate default fields by running:

```sh
./psinad -handler=help_param -p param.json
```
This command will generate a new `param_gen.json` file in your workspace directory (specified by the `-d` flag). Finally, a full parameter file may look like this:

```txt
{
    "model": "LVCM",
    "model_param" : {
        "lvcm_flag": "PYR24",
        "N": 24,
        "F": 2,
        "occ": 1,
        "dt": "0.1 fs", // can appear both model_param and solver_param fields, but former is prior
        "tend": "500.0 fs",
        "unit_dt": "1.0 fs",
        "temperature": "300 K",
        "custom defined (not used)": 0,  // no-effect with additional paramters
    },
    "solver": "CMM",
    "solver_param": {
        "use_cv" : true,
        "sstep": 10,
        "N_mc": 1000,
        "dt": "0.2 fs",
    },
    "result": [
        // ...
    ],
    // additional keywors enable by command line arguments
    "handler": "parallel",
    "dump": "final", // it will generate a lot of trash file for parallel handler
    "directory": "default",
    // ...
}
```

The `result` field in this earlier format selected the outputs described below.

### Historical output rules

The gflags `-d`, `-dump`, `-backup_time`, and the keyword result in the custom JSON configuration file determine the content of the outputs. These outputs consist of two types of file formats, both located under the working directory.

One format is the dataset file (.ds), which you can dump during or after the simulation. For more details about the (.ds) format, please refer to [DataSet reader and writer](../../../../src/nad/core/src/DataSet.cpp). (This format can also be converted into HDF5 format). The outputs in (.ds) format may appear as follows:
```txt
...
backup.1.occ_nuc 
psnd_int        1
                1

backup.1.p 
psnd_real       1  
1.26779265e+02

backup.1.x 
psnd_real       1  
2.22689348e+01
...
```

The other format consists of (.dat) files containing data generated by the record kernel (Kernel_Record), following the rules specified in the "result" field. The contents of the (.dat) outputs may appear as follows:
```txt
               t            stat         I0Ekin0         I0Epot0         I0Etot0        ...
  0.00000000e+00               1  0.00000000e+00  4.24824397e-01  4.24824397e-01        ...
  5.00000000e-01               1  3.47060399e-03  4.21353793e-01  4.24824397e-01        ...
  1.00000000e+00               1  1.36565516e-02  4.11167845e-01  4.24824397e-01        ...
  1.50000000e+00               1  2.99105741e-02  3.94913823e-01  4.24824397e-01        ...
  2.00000000e+00               1  5.12481759e-02  3.73576221e-01  4.24824397e-01        ...
  2.50000000e+00               1  7.64675310e-02  3.48356866e-01  4.24824397e-01        ...
  3.00000000e+00               1  1.04281374e-01  3.20543023e-01  4.24824397e-01        ...
  3.50000000e+00               1  1.33438318e-01  2.91386079e-01  4.24824397e-01        ...
  4.00000000e+00               1  1.62817428e-01  2.62006969e-01  4.24824397e-01        ...
```

For example, if you want output the coordinate and momentum of each trajectory, you can use
```txt
{
    "result": [
        "$COORDINATE",  
        "$MOMENTUM", 
        // ... other keywords by orders
    ],
}
```
The intrinsically built keywords are listed as:

|   Keywords    |   Meaning                                                                                             |
|:--------------|:------------------------------------------------------------------------------------------------------|
|   $COORDINATE |   The coordinate of the nuclear DOFs                                                                  |
|   $MOMENTUM   |   The momentum of the nuclear DOFs                                                                    |
|   $VELOCITY   |   The velocity of the nuclear DOFs                                                                    |
|   $FORCE      |   The force of the nuclear DOFs                                                                       |
|   $RHO        |   The Ehrenfest's density of the electronic DOFs                                                      |
|   $KK_CPS     |   The kernel-kernel time correlation function by CPS (i.e., CMM)                                      |
|   $KK_SQC     |   The kernel-kernel time correlation function by SQC-TW (etc.)                                        |
|   $KK_CW1     |   The kernel-kernel time correlation function by CW1                                                  |
|   $KK_MM      |   The kernel-kernel time correlation function by Meyer-Miller form (including FOCUS dynamics)         |
|   $KK_GDTWA   |   The kernel-kernel time correlation function by GDTWA                                                |

**Advanced Usage**

Keywords prefixed with "$" denote several intrinsic rules. For more advanced control over the simulation outputs, you can utilize psnd's result rule syntax.
- Without the "$" prefix, you can access any variable names defined in the DataSet. The variable names follow the name syntax `NAME{field@time}<ESSHAPE>`. In this approach, if the symbol is not in the DataSet, psnd will report an error. (To view available variables in the DataSet, use the `-handler=help_dataset` flag).
- You can use the `NAMEOUT (NAME1, NAME2, ..., NAMEk) = FORMULA` format (where each name obeys the name syntax) to output custom-defined variables. If `NAMEOUT` is not defined in the DataSet, psnd will assist in defining it.
- This syntax also allows for more complex rules, enabling both einsum rules and formula parsing. For examples of all possible types of rules in the result, refer to the documentation.

Full examples of different rules is shown as:
```txt
{
    "result": [
        // Intrinsic keywords
        "$...",

        // WARNING: The following usages are intended for experts only.

        // Short rules for single variables
        "x",        // x variable defined in field "integrator.x"
        "x{model}", // x variable defined in field "model.x"
        "x{@0}",    // x variable defined in field "integrator.x" but only valued at t=0 time
        "x<[0]>",   // 0-th component of the variable x

        // Short rules for compound variables
        "*X: R<ikjl> (K<kl>) = _1 * _2", // Output all KK correlations
        "B (X{result@0}<ij>, K<kl>) = _1 ^2", // Output all KK correlations

        "KK<ijkl>(K{@0}<ij>, K<kl>) = _1 * _2", // Output all KK correlations
        "KK<ij>  (K{@0}<ii>, K<jj>) = _1 * _2", // Output only diagonal KK correlations
        "KK<ij>  (K{@0}<[occ][occ]>, K<jj>) = _1 * _2", // Output only diagonal KK correlations

        // A full rule example
        {
            "rule": "KK<ijkl>(K{@0}<ij>, K<kl>) = _1 * _2",
            "mode": "average",      // Modes: average, each, initial, final
            "save": "CMM_KK",       // Save as CMM_KK instead of res.dat
            "format": "default",    // Supports XYZ for coordinate for real systems
        }
    ]
}
```

<div class="section_buttons">

| Previous                        |                              Next |
|:--------------------------------|----------------------------------:|
| [Installation](installation.md) | [Development](../doc_develop/development.md)     |
</div>