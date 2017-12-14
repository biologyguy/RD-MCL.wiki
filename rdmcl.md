## Main program in the suite. Got orthogroups?



### Generalized usage
`$: rdmcl input_file <args>`

**input_file**: A sequence file in any of the [supported formats](https://github.com/biologyguy/BuddySuite/wiki/Supported-formats).

**args**: All flagged arguments are explained in detail below.

### Arguments
#### -o, --outdir
Specify where results should be written to. By default, a folder will be made in the current working directory with the name `rdmcl-dd-mm-yyyy`.

_NOTE: Folder contents will be overwritten!_

#### -rs, --r_seed
Specify a random seed for repeating a specific run

#### -sql, --sqlite_db
If RD-MCL has already created a SQLite database, reusing it can speed things up

#### -psi, --psipred_dir
If RD-MCL has already calculated PSI-Pred files, point to the directory

#### -ts, --taxa_sep
Specify the string that separates taxa ids from gene names (default='-')

#### -ch, --chains
Specify how many MCMC chains to run (default=3)

#### -wlk, --walkers
Specify how many Metropolis-Hastings walkers are in each chain (default=3)

#### -cnv, --converge
Set minimum Gelman-Rubin PSRF value for convergence (default=1.1)

#### -cpu, --max_cpus
Specify the maximum number of cores RD-MCL can use (default=21)

#### -lwt, --lock_wait_time
Specify num seconds a process should wait on the SQLite database before crashing out (default=1200)

#### -mcs, --mcmc_steps
Specify a max number of MCMC steps (default=auto-detect)

#### -op, --open_penalty
Penalty for opening a gap in pairwise alignment scoring (default=-5)

#### -ep, --ext_penalty
Penalty to extend a gap in pairwise alignment scoring (default=0)

#### -wdb, --workdb
Specify the directory that independent workers will be monitoring

#### -algn_m, --align_method
Specify which alignment algorithm to use (supply full path if not in $PATH)

#### -algn_p, --align_params
Supply alignment specific parameters

#### -r, --resume
Try to pick up where a previous run left off (this breaks r_seed).

#### -f, --force
Try to run no matter what.

#### -q, --quiet
Suppress output during run (only final output is returned)