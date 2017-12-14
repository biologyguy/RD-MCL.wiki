## Main program in the suite. Got orthogroups?
Before running RD-MCL for the first time, please execute the setup script as follows:

`$: rdmcl -setup`

This will ensure that certain dependencies are properly installed on your system.


### Generalized usage
`$: rdmcl input_file <args>`

**input_file**: A sequence file in any of the [supported formats](https://github.com/biologyguy/BuddySuite/wiki/Supported-formats).

**args**: All flagged arguments are explained in detail below.

### Arguments
#### -o, --outdir &nbsp;&nbsp;( _path_ )
Specify where results should be written to. By default, a folder will be made in the current working directory
 with the name `rdmcl-dd-mm-yyyy`.

_NOTE: Folder contents will be overwritten!_

#### -wdb, --workdb &nbsp;&nbsp;( _path_ )
Specify the directory where [worker nodes](launch_workers) are monitoring a queue. If any workers are detected, RD-MCL
 will pass off its 'hard' work to the queue. 

#### -rs, --r_seed &nbsp;&nbsp;( _int_ )
RD-MCL is a heuristic approach, which means the results may change slightly from run-to-run. For reproducibility, you
 can specify the random seed to get the same results if starting from the same data and parameters.

#### -sql, --sqlite_db &nbsp;&nbsp;( _path_ )
RD-MCL stores multiple sequence alignments and all-by-all similarity graphs in a SQLite database. If you want to reuse
 a database, or keep all of the data from multiple runs in the same place, specify with this flag.

#### -psi, --psipred_dir &nbsp;&nbsp;( _path_ )
Secondary structure predictions are included in the similarity scores between sequences. These predictions are saved as
 .ss2 files in the `psipred` directory and can be reused by subsequent runs if you point to that folder.

#### -ts, --taxa_sep &nbsp;&nbsp;( _char_ )
All sequences must be prefixed if a species identifier and a separation character. By default, RD-MCL will look for the
 hyphen (-) character, but this can be overridden if necessary.

#### -ch, --chains &nbsp;&nbsp;( _int_ )
Specify how many MCMC chains are included in the run (default=3)

#### -wlk, --walkers &nbsp;&nbsp;( _int_ )
Specify how many Metropolis-Hastings walkers are in each chain (default=3)

#### -cpu, --max_cpus &nbsp;&nbsp;( _int_ )
Specify the maximum number of cores RD-MCL can use (default=21). Note that this does not work perfectly, and RDMCL may
 use more cores than this value is set to.

#### -cnv, --converge &nbsp;&nbsp;( _float_ )
Set minimum [Gelman-Rubin potential scale reduction factor](http://bit.ly/2o7XnSc) value for convergence. The closer
 to 1.0, the longer it will take to reach convergence (default=1.1).

#### -mcs, --mcmc_steps &nbsp;&nbsp;( _int_ )
Specify a maximum number of MCMC steps allowed (default=auto-detect, min=100). If not set, convergence is detected using
 the [Gelman-Rubin method](http://bit.ly/2o7XnSc).

#### -algn_m, --align_method &nbsp;&nbsp;( _str_ or _path_ )
Specify a supported [alignment algorithm](http://bit.ly/2o1KetI) to perform the multiple sequences alignments used by 
 RD-MCL to create all-by-all similarity matrices. If the program is in your $PATH then supply its name, otherwise supply the full path to
 the executable (default=clustalo).

#### -algn_p, --align_params &nbsp;&nbsp;( _str_ )
If you want to modify the parameters of the multiple sequence alignment, pass them in between double quotes
 ("--params etc").

#### -op, --open_penalty &nbsp;&nbsp;( _float_ )
Penalty for opening a gap in pairwise alignment scoring (default=-5)

#### -ep, --ext_penalty &nbsp;&nbsp;( _float_ )
Penalty to extend a gap in pairwise alignment scoring (default=0)

#### -lwt, --lock_wait_time &nbsp;&nbsp;( _int_ )
Specify how long a process should wait on the SQLite database before crashing out (default=1200). This is largely a
 development argument and you should not need to change it. If you do, please leave a note in the 
 [GitHub issue tracker](https://github.com/biologyguy/RD-MCL/issues).

#### -r, --resume
RD-MCL dumps its MCMCMC chains as it progresses and can pick a run back up later in the event of a crash. 
 If you want it to try and resume a broken run, pass in this flag (note that it overrides and breaks r_seed).

#### -f, --force
RD-MCL will warn you if you try to do something it thinks might be wrong (e.g., passing in very large datasets). If you
 are certain you know what you are doing, you can suppress these warnings with --force.

#### -q, --quiet
This does not completely eliminate output currently, but it makes it less verbose.