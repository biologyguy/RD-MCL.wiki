# Curating putative orthogroups with RD-MCL
__NOTE:__ This tutorial is not finished yet! The goal is to have it done by Sept. 20th.

In the following tutorial, we will perform an end-to-end walkthrough of a workflow that can leave you with high quality orthogroup assignments for a gene family. 

A quick note up front: RD-MCL is computationally intensive – Some of the examples below could take over a week to run on a basic workstation. The good news is that all results files have been saved to the GitHub repository and links are provided in the appropriate sections, so feel free to terminate jobs after you learn how to get them running and grab the pre-calculated output to carry on with. Now without further ado, the tutorial! 

### Table of Contents
- [Setup](#setup)
- [Preamble](#preamble)
- [Pre-generated files](#list-of-files-created-through-the-tutorial)
- [Step 1](#step-1-acquiring-human-protein-sequences-from-refseq): Acquiring human protein sequences from RefSeq
- [Step 2](#step-2-blast-search-refseq-for-casc-domains): BLAST search RefSeq for CASc domains
- [Step 3](#step-3-filter-blast-hits): Filter BLAST hits
- [Step 4](#step-4-select-sequences-for-rd-mcl): Select sequences for RD-MCL
- [Step 5](#step-5-run-rd-mcl): Run RD-MCL
- [Step 6](#step-6-analyzing-rd-mcl-results): Analyzing RD-MCL results
- [Step 7](#step-7-visualize-rd-mcl-results): Visualize RD-MCL results
- [Step 8](#step-8-assign-orthogroup-names): Assign orthogroup names
- [Step 9](#step-9-assign-the-sequences-not-included-in-rd-mcl-to-the-correct-orthogroups): Assign the sequences not included in RD-MCL to the correct orthogroups

### Setup
Before we get started, you will need to ensure that:

1. You are working on a *NIX system (most likely Linux or Mac OS X)
1. You can launch a bash shell and have at least a rudimentary understanding of how to navigate within that shell 
    * (if this is an issue, start by working through this [excellent tutorial provided by the Software Carpentry Foundation](https://swcarpentry.github.io/shell-novice/))
1. [Python3 and RD-MCL](Installation-Guide) are installed
1. [BuddySuite](https://github.com/biologyguy/BuddySuite/wiki/Installation-Guide) is installed
1. The alignment program [Clustal Omega](Clustal-Omega) is installed
1. You have an active internet connection on the machine you will be follow along on

### List of files created through the tutorial
All of the files downloaded/generated during this tutorial can be accessed from this list if you do not want to create them yourself.

__Download files__
* [hsap_casp2.gb]()
* [hsap_casp2_casc.fa]()
* [casc_blast.csv]()
* [casc_blast_accns.txt]()
* [refseq_casps.gb]()
* [arthropod_casps.fa], [bird_casps.fa](), [fish_casps.fa](), [mammal_casps.fa]()
* [rdmcl_example_output.tar.gz]()

### Preamble
The [caspases](https://en.wikipedia.org/wiki/Caspase) will be used as our example protein family for this tutorial, because they are widely distributed across the Metazoa, there is diversity among the individual proteins, the family as a whole has already enjoyed considerable attention and annotation, and the presence of a CASc domain can be used as the minimum requirement to classify a protein as a caspase. This final point is particularly important, because it constitutes the *human imposed definition* of the family. **Whichever family you choose to study on your own, be very clear about this definition up front!**

Why? Consider that genomic plasticity is a fact of life, leading to all manner of complications when we try to reconstruct the lineage of specific genomic regions. Indels are rampant over evolutionary time, as is wholesale domain swapping, so it is rare for any two genes to be homologous along their entire length. Therefore, contemporary genetic nomenclature is largely a convenience that we use to help us understand patterns and function, not a rigorous means of documenting precise homology and decent.

For example, consider the domain architecture of the mammalian caspases below.

<p align="center"><img src="https://openi.nlm.nih.gov/imgs/512/356/3347503/PMC3347503_AN20758251-01-080-g003.png"></p>

<p align="center"><a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3347503/">Lavrik and Krammer, <i>Acta Naturae.</i> <b>2009</b> Apr; 1(1): 80–83</a></p>

They all contain large and small catalytic domains, which presumably share homologous residues across most of their lengths, but the N-termini of each protein has some combination of DEDs and CARDs (or nothing at all). Therefore, the proteins in this 'family' are fusions of several disparate domains, and the community has decided that the catalytically active domains are the most pertinent for naming purposes. But what if the first people to study caspases were only interested in its protein binding properties? What if they decided that CARD domains were the most important feature? There are dozens of other [CARD containing proteins](https://en.wikipedia.org/wiki/CARD_domain#List_of_CARD_containing_proteins), so one may argue that the naming convention we currently have is simply a quirk of history.

The takeaway message is to not get too hung up on a protein or gene's name, but instead to ask yourself what it is about a particular class of protein that you find the most interesting. What defining features are homologous across all of the 'family' you want to study? Once you have answered that question, you're all set to sub-classify them into useful orthogroups.

### Step 1: Acquiring an initial caspase sequence from RefSeq

We will begin by searching the well-curated [RefSeq database](https://www.ncbi.nlm.nih.gov/refseq/) for the human caspase-2 sequence using DatabaseBuddy (part of [BuddySuite](https://github.com/biologyguy/BuddySuite)).

Launch DatabaseBuddy and follow along. Hopefully the DatabaseBuddy commands will be intuitive, but if you're feeling lost there's a [BuddySuite tutorial](https://github.com/biologyguy/BuddySuite/wiki/Tutorial) that you may want to go through before continuing:

```bash
$: databasebuddy

DbBuddy> database ncbi_prot

DbBuddy> search "Homo sapiens[Organism] AND caspase-2*[Protein Name] AND srcdb_refseq[PROP]"

DbBuddy> show
```

If all has gone well, you should see a similar output as shown below after running the `show` command:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png)

You'll notice that our search has pulled in a few more sequences than we wanted, but NP_116764.2 (highlighted) looks like the primary isoform, so `keep` that one and `fetch` the sequence as a GenBank file.

```bash
DbBuddy> keep "NP_116764.2"

DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write hsap_casp2.gb

DbBuddy> quit
```

### Step 2: PSI-BLAST search RefSeq for CASc domains
We are starting with the human caspase-2 sequence because it is well curated. As stated in the [preamble](Tutorial#preamble), the catalytic CASc domain is the common feature we have assigned to the family, so let's use [SeqBuddy](https://github.com/biologyguy/BuddySuite/wiki/SeqBuddy) to extract that feature from caspase2 and redirect it into a FASTA file.

```bash
$: seqbuddy hsap_casp2.gb --extract_feature_sequences CASc --out_format fasta > hsap_casp2_casc.fa

```

Now use PSI-BLAST to query the RefSeq database for other sequences containing a CASc domain. Navigate to the [NCBI BLASTP web portal](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE=Proteins&PROGRAM=blastp&RUN_PSIBLAST=on) and run your search after changing the default parameters as marked with red arrows below:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png)

You should get back almost 6000 results from the first search, but we want to iterate the PSI-BLAST a few times to pull out as many as possible. Click the "Go" button to do so:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/psiblast_iterate.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/psiblast_iterate.png)

After the third or fourth iteration, you should be seeing less than ten new records being identified, so call it quits at that point. Download the CSV hit-table:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png)

Rename the file to something a little more meaningful.

```bash
$: mv /path/to/Downloads/<name of your file> ./casc_blast.csv
```

### Step 3: Filter BLAST hits
Pull out the uniq accession numbers from the hit table using the following UNIX commands and regular expression:

```bash
$: cut -f2 -d "," casc_blast.csv | \
awk 'match($0,"[NX]P_[0-9]+(.[0-9]+)?") {print substr($0,RSTART,RLENGTH)}' | \
sort | uniq > casc_blast_accns.txt
```

Now load the accessions up into DatabaseBuddy to get a better look at what was returned.

```
$: databasebuddy casc_blast_accns.txt

DbBuddy> sort organism

DbBuddy> show 100
```

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png)

Many of the records are alternate splice variants/isoforms. Although this is useful information in many contexts, splice variants are not homologs (they are literally the same gene!), so they need to be filtered down to a representative transcript. Let's remove everything except the primary variants, and also get rid of anything marked as partial or LOW QUALITY.

```bash
DbBuddy> remove "[iI]soform (X1[0-9]|X[2-9])" "[iI]soform (1[0-9]|[2-9])" "[iI]soform [b-zB-Z]"

DbBuddy> remove "LOW QUALITY PROTEIN" "partial"

```

This leaves just under 3,000 sequences.

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png)

If we sort the records from largest to smallest, we also see a few that are very large. The average caspase is less than 400 residues, so let's filter out the thirty-ish sequences that are greater than 1000 residues. RD-MCL may still run fine if you leave these sequences in, but the long stretches of non-homologous residues could throw off the multiple sequence aligner, which would reduce the accuracy of the underlying similarity score calculations.

```bash
DbBuddy> sort length reverse

DbBuddy> show 100

DbBuddy> remove (length>1000)

```

Fetch the records and save them in GenBank format:

```bash
DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write refseq_casps.gb

DbBuddy> quit

```

### Step 4: Select sequences for RD-MCL
When you installed RD-MCL, it came pre-packaged with another program called `split_gb_by_taxa`. Use it now to visualize the taxonomic distribution of the records you just curated (note that the `-l` flag stands for `--level`, and controls how deeply it goes into the taxonomy):

```bash
$: split_gb_by_taxa refseq_casps.gb -l 3

Eukaryota    2957
 |Metazoa    2957
 | |Hemichordata    18
 | | |Enteropneusta    18
 | |Porifera    30
 | | |Demospongiae    30
 | |Platyhelminthes    8
 | | |Trematoda    8
 | |Echinodermata    42
 | | |Eleutherozoa    42
 | |Placozoa    1
 | | |Trichoplax    1
 | |Cnidaria    81
 | | |Anthozoa    59
 | | |Hydrozoa    22
 | |Chordata    1996
 | | |Craniata    1943
 | | |Cephalochordata    38
 | | |Tunicata    15
 | |Lophotrochozoa    156
 | | |Brachiopoda    42
 | | |Annelida    5
 | | |Mollusca    109
 | |Ecdysozoa    625
 | | |Scalidophora    4
 | | |Nematoda    16
 | | |Arthropoda    605
```

The first thing that should be jumping out at you is how unbalanced the taxonomic distribution is. There is currently a strong bias in our public databases towards vertebrates and to a lesser extent insects, so don't be fooled into thinking there is a dearth of caspases throughout broad swaths of the _Metazoa_; in reality, we just haven't sequenced them yet. 

RD-MCL deals reasonably well with imbalances, but the final results will be cleaner and easier to interpret if we start by focusing on some of the clades with high coverage. Let's begin by digging deeper into the distribution within the chordates:

```bash
$: seqbuddy refseq_casps.gb --keep_taxa Chordata | split_gb_by_taxa -l 6

Eukaryota    1996
 |Metazoa    1996
 | |Chordata    1996
 | | |Craniata    1943
 | | | |Vertebrata    1943
 | | | | |Chondrichthyes    11
 | | | | | |Elasmobranchii    3
 | | | | | |Holocephali    8
 | | | | |Euteleostomi    1932
 | | | | | |Actinopterygii    545
 | | | | | |Lepidosauria    45
 | | | | | |Coelacanthiformes    10
 | | | | | |Amphibia    37
 | | | | | |Archelosauria    476
 | | | | | |Mammalia    819
 | | |Cephalochordata    38
 | | | |Branchiostomidae    38
 | | | | |Branchiostoma    38
 | | | | | |floridae    19
 | | | | | |belcheri    19
 | | |Tunicata    15
 | | | |Ascidiacea    15
 | | | | |Enterogona    15
 | | | | | |Phlebobranchia    15
```

Great! It looks like three distinct groups within the Euteleostomi have high coverage: the _Actinopterygii_ (fish), _Archelosauria_ (turtles, crocodiles, birds), and _Mammalia_. Run `split_gb_by_taxa -l 0` on each of these clades in turn and observe the number of genes present in each species, this will give you an approximate idea as to how many orthogroups to expect:

```bash
$: seqbuddy refseq_casps.gb --keep_taxa Archelosauria | split_gb_by_taxa -l 0

...
 | | | | | | | | | | | | | | |Passeroidea    23
 | | | | | | | | | | | | | | | |Estrildidae    18
 | | | | | | | | | | | | | | | | |Estrildinae    18
 | | | | | | | | | | | | | | | | | |Taeniopygia    10
 | | | | | | | | | | | | | | | | | | |guttata    10
 | | | | | | | | | | | | | | | | | |Lonchura    8
 | | | | | | | | | | | | | | | | | | |striata domestica    8
 | | | | | | | | | | | | | | | |Fringillidae    5
 | | | | | | | | | | | | | | | | |Carduelinae    5
 | | | | | | | | | | | | | | | | | |Serinus    5
 | | | | | | | | | | | | | | | | | | |canaria    5
 | | | | | | | | | | | | | | |Pipridae    11
 | | | | | | | | | | | | | | | |Lepidothrix    5
 | | | | | | | | | | | | | | | | |coronata    5
 | | | | | | | | | | | | | | | |Manacus    6
 | | | | | | | | | | | | | | | | |vitellinus    6
 | | | | | | | |Crocodylia    22
 | | | | | | | | |Alligatoridae    13
 | | | | | | | | | |Alligatorinae    13
 | | | | | | | | | | |Alligator    13
 | | | | | | | | | | | |sinensis    8
 | | | | | | | | | | | |mississippiensis    5
 | | | | | | | | |Longirostres    9
 | | | | | | | | | |Crocodylidae    5
 | | | | | | | | | | |Crocodylus    5
 | | | | | | | | | | | |porosus    5
 | | | | | | | | | |Gavialidae    4
...
```

By my guess, we should anticipate around 10 major orthogroups for each of these clades. If you observe 20+ genes in each species for your pet protein family, than you would expect closer to twenty, and likewise, expect much fewer if you only see two or three genes per species. It's just a rough estimate.

Let's prepare each group for RD-MCL:

```bash
$: seqbuddy refseq_casps.gb --keep_taxa Actinopterygii | seqbuddy --prepend_organism --out_format fasta > fish_casps.fa

$: seqbuddy refseq_casps.gb --keep_taxa Archelosauria | seqbuddy --delete_taxa Taeniopygia | seqbuddy --prepend_organism --out_format fasta > bird_casps.fa

$: seqbuddy refseq_casps.gb --keep_taxa Mammalia | seqbuddy --prepend_organism --out_format fasta > mammal_casps.fa
```
(Note: _Taeniopygia_ was deleted because it's name clashed with a species in another clade that was less well covered)

We'll also collect the _Arthropoda_ sequences as our fourth group (removing _Camponotus_ to prevent a naming conflict). 

```bash
$: seqbuddy refseq_casps.gb --keep_taxa Arthropoda | seqbuddy --delete_taxa Camponotus | seqbuddy --prepend_organism --out_format fasta > arthropod_casps.fa

```

In each of the commands above, there is a final call to the SeqBuddy function `prepend_organism`. This creates and appends a four character species identifier (first character of the genus name, and first three characters from species) to each gene in the dataset, as is required by RD-MCL. If there are naming conflicts, you can choose to remove any sequences from one of the colliding species, as I chose to do above, or increase the length of the identifier by passing an integer greater than 4 to the `prepend_organism` call. 

### Step 5: Run RD-MCL
RD-MCL builds all-by-all similarity graphs among the sequences it is provided; this step can become very computationally expensive because these types of problems grow quadratically (i.e., doubling the number of sequences quadruples the runtime, at minimum). On my workstation, which runs 12 hyper-threaded processors, I can process 100 sequences in a few hours, while 800 sequences takes more than a week. If you have access to a cluster, I strongly recommend [parallelizing the job](Parallelizing-on-a-Cluster) for more than a couple hundred sequences.

At this point, running RD-MCL is straightforward; at minimum, call the program and tell it where the sequence file is:

```bash
$: rdmcl bird_casps.fa
```

However, it's helpful to include two more options:

```bash
$: rdmcl bird_casps.fa --outdir bird --r_seed 12321
```

`--outdir` lets you send the output files to a more meaningfully named directory, and `--r_seed` sets the random seed of the pseudo-random number generator, allowing you to reproduce a run if necessary. This is also useful if a job is killed for some reason before it completes, because most of the 'hard' work will already be finished and stored in a SQLlite database.

You can grab all of the results from [here]().

### Step 6: Analyzing RD-MCL results
The first file to look at is rdmcl.log

```text
*************************** Recursive Dynamic Markov Clustering ****************************
RD-MCL version 1.0.4

Public Domain Notice
--------------------
This is free software; see the LICENSE for further details.
There is NO warranty; not even for MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.
Questions/comments/concerns can be directed to Steve Bond, steve.bond@nih.gov
--------------------

********************************************************************************************

Function call: /home/bondsr/bioinf_tools/rdmcl bird_casps.fa bird_casps -rs 1 -q -cpu 16 -wdb /data/bondsr/workers/
Date: 18:54-14-09-2017

** Environment setup **
Random seed used for this run: 1

Working directory: /spin1/users/bondsr/caspases
Output directory:
    /spin1/users/bondsr/caspases/bird_casps
SeqBuddy version: 1.3.b1
AlignBuddy version: 1.3.b1

Alignment method: CLUSTALO 1.2
Additional alignment parameters: None
TrimAl values: ['gappyout', 0.5, 0.75, 0.9, 0.95, 'clean']

Launching SQLite Daemons
Checking that the format of all sequence ids matches 'taxa-gene'
    466 sequences PASSED
67 unique taxa present
mkdir bird_casps/alignments
mkdir bird_casps/mcmcmc
mkdir bird_casps/sim_scores
mkdir bird_casps/psi_pred

** PSI-Pred **
Executing PSI-Pred on 466 sequences
	-- finished in 1 min, 3 sec --
	files saved to bird_casps/psi_pred/

** All-by-all graph **
gap open penalty: -5
gap extend penalty: 0
Generating initial all-by-all similarity graph (108345 comparisons)
 written to: bird_casps/sim_scores/complete_all_by_all.scores
	-- finished in 7 min, 38 sec --

Base cluster score: 228.6571

** Recursive MCL **
Auto detect MCMCMC convergence
Gelman-Rubin convergence breakpoint: 1.1
Number of MCMC chains: 3
Number of Metropolis-Hastings walkers per chain: 3
Total MCL runs: 4502
	-- finished in 16 hrs, 27 min, 6 sec --

** Iterative placement of orphans and paralog RBHC removal **
	-- finished in 52 min, 58 sec --

Placing any collapsed paralogs into their respective clusters
Preparing final_clusters.txt
	-- finished in 0 sec --

Total execution time: 17 hrs, 28 min, 45 sec
Final score: 1084.8214
Clusters written to: bird_casps/final_clusters.txt
```

### Step 7: Visualize RD-MCL results


### Step 8: Assign orthogroup names


### Step 9: Assign the sequences not included in RD-MCL to the correct orthogroups



[//]: # (A tree with the CASc domain may place two genes very closely together, but their other domains would push them far apart.) RID-T92YEB5F014

TBVDYKHG014