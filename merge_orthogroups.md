## Check and merge closely related orthogroups pre-classified by RD-MCL
This facilitates a semi-manual final polishing step, allowing you to test the appropriateness of folding a small orthogroup into a larger one if your knowledge of the protein family suggests RD-MCL may have broken up clusters erroneously. If you are convinced the clusters should be merged, this tool can also do the merge for you.

### Generalized usage
`$: merge_orthogroups rdmcl_dir group_name <args>`

**rdmcl_dir**: Path to an RD-MCL output directory.

**group_name**: Specify which orthogroup to test. Groups are named 'group_0_*'.
 
**args**: All flagged arguments are explained in detail below.

### Arguments
#### -m, --merge


### Examples with expected output

```bash
$: merge_orthogroups caspases group_0_17
```

[<p align="center"><img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/merge_orthogroups.png" /></p>](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/merge_orthogroups.png)

