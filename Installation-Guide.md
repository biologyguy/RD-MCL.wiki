## Installing Python3
RD-MCL requires Python 3.5 or higher to run. While you can [install python directly form python.org](https://www.python.org/downloads/), it is highly recommended that you use the Anaconda distribution instead,
as it bundles a package manager and virtual environment platform along with the Python interpreter. Installation is usually straightforward, so begin by following the instructions on the main [Anaconda download page](https://www.continuum.io/downloads) for your specific operating system.

## Getting started with conda
Once installed, you should be able to access the `conda` program from the command line (make sure you restart your terminal). It's often a good idea to set up a virtual environment to prevent dependency conflicts, allowing you to safely experiment with new software without fear of interfering with other key system functionality. While completely optional, if you do decide to create a dedicated environment for BuddySuite you can set it up as follows (on a Unix system):

```
$: conda create -n rdmcl python=3.6
$: source activate rdmcl
```
When you are done with RDMCL for the day, you can easily go back to your original environment:

`$: source deactivate`

## Getting a copy of RD-MCL
