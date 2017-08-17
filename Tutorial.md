# Curating putative orthogroups with RD-MCL
In the following tutorial, we will perform an end-to-end walkthrough of a workflow that can ultimately leave you with high quality orthogroup assignments for a gene family.

### Table of Contents
- [Setup](#setup)
- [Preamble](#preamble)
- [Step 1](#step-1-acquiring-human-protein-sequences-from-refseq): Acquiring human protein sequences from RefSeq
- [Step 2](#step-2-blast-search-refseq-for-casc-domains): BLAST search RefSeq for CASc domains
- [Step 3](#step-3-filter-blast-hits): Filter BLAST hits
- [Step 4](#step-4-expand-taxonomic-coverage-of-casc-containing-proteins): Expand taxonomic coverage of CASc containing proteins
- [Step 5](#step-5-select-sequences-for-rd-mcl): Select sequences for RD-MCL
- [Step 6](#step-6-run-rd-mcl): Run RD-MCL
- [Step 7](#step-7-visualize-rd-mcl-results): Visualize RD-MCL results
- [Step 8](#step-8-assign-orthogroup-names): Assign orthogroup names
- [Step 9](#step-9-assign-the-sequences-not-included-in-rd-mcl-to-the-correct-orthogroups): Assign the sequences not included in RD-MCL to the correct orthogroups

### Setup
Before we get started, you will need to ensure that:

1) You are working on a *NIX system (most likely Linux or Mac OS X)
1) [Python3 and RD-MCL](Installation-Guide) are installed
1) [BuddySuite](https://github.com/biologyguy/BuddySuite/wiki/Installation-Guide) is installed
1) The alignment program [Clustal Omega](http://www.clustal.org/omega/) is installed 
1) You have an active internet connection on the machine you will be using to follow along with the tutorial
1) Having a GUI text editor that you are familiar with is optional, but recommended

### Preamble
We are going to use the [caspases](https://en.wikipedia.org/wiki/Caspase) as our example protein family for this tutorial, because it is widely distributed across the Metazoa, there is significant diversity among the individual proteins, the family as a whole has already enjoyed considerable attention and annotation, and the presence of a CASc domain can be used as the minimum requirement to classify a protein as a caspase. This final point is particularly important, because it constitutes the *human imposed definition* of the family. **Whichever family you choose to study on your own, be very clear about this definition up front!**

Why? Consider that genomic plasticity is a fact of life, leading to all manner of complications when we try to reconstruct the lineage of specific genomic regions. Indels are rampant over evolutionary time, as is wholesale domain swapping, so it is rare for any two genes to be homologous along their entire length. Therefore, contemporary genetic nomenclature is a largely a convenience that we use to help us understand patterns and function, not a rigorous means of documenting precise homology and decent.

For example, consider the domain architecture of the mammalian caspases below.

<p align="center"><img src="https://openi.nlm.nih.gov/imgs/512/356/3347503/PMC3347503_AN20758251-01-080-g003.png"></p>

<p align="center"><a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3347503/">Lavrik and Krammer, <i>Acta Naturae.</i> <b>2009</b> Apr; 1(1): 80–83</a></p>

They all contain large and small catalytic domains, which presumably share homologous residues across most of their lengths, but the N-termini of each protein has some combination of DEDs and CARDs (or nothing at all). Therefore, the the proteins in this 'family' are fusions of several disparate domains, and the community has decided that the catalytically active domains are the most pertinent for naming purposes. But what if the first people to study caspases were only interested in its protein binding properties? What if they decided that CARD domains were the most important feature? There are dozens of other [CARD containing proteins](https://en.wikipedia.org/wiki/CARD_domain#List_of_CARD_containing_proteins), so one may argue that the naming convention we currently have is simply a quirk of history.

The takeaway message is to not get too hung up on a protein or gene's name, but instead to ask yourself what it is about a particular class of protein that you find the most interesting. What defining features are homologous across all (or most) of the 'family' you want to study? Once you have answered that question, you are all set to sub-classify them into useful orthogroups.

### Step 1: Acquiring human protein sequences from RefSeq

We will begin by searching the well-curated [RefSeq database](https://www.ncbi.nlm.nih.gov/refseq/) for human caspase sequences using DatabaseBuddy (part of [BuddySuite](https://github.com/biologyguy/BuddySuite)).

Launch DatabaseBuddy and follow along:

```bash
$: databasebuddy

DbBuddy> database ncbi_prot

DbBuddy> search (Homo sapiens[Organism]) AND caspase*[Protein Name]

DbBuddy> keep "NP_" "caspase-"

DbBuddy> remove "[iI]soform [b-zB-Z2-9]"

DbBuddy> sort comments

DbBuddy> show
```

Hopefully the DatabaseBuddy commands are intuitive, but if you're feeling lost there is a [BuddySuite tutorial](https://github.com/biologyguy/BuddySuite/wiki/Tutorial) that you may want to go through before continuing. If all has gone well, you should see similar output as shown below after running the `show` command:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png)

You'll notice that there are a few duplicate sequences. Let's just remove them manually and then fetch the actual sequences as a GenBank file.

```bash
DbBuddy> remove 'NP_001244047.1' 'NP_116786.1' 'NP_001253985.1' 'NP_203125.1'

DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write hsap_casps.gb

DbBuddy> quit
```

### Step 2: BLAST search RefSeq for CASc domains
We are starting with the human sequences because they are well curated. As stated in the [preamble](Tutorial#preamble), the catalytic CASc domain is the common feature we will use to designate a sequence as belonging to the family we are currently sub-classifying, so let's us [SeqBuddy](https://github.com/biologyguy/BuddySuite/wiki/SeqBuddy) to pull those specific regions out of the sequences we just downloaded and push them into a FASTA file.

```bash
$: seqbuddy hsap_casps.gb --extract_feature_sequences CASc --out_format fasta > hsap_casc.fa

```

We now want to BLAST RefSeq for any other sequences containing CASc domains. Navigate to the [NCBI BLASTP web portal](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp&PAGE_TYPE=BlastSearch) and run your search with the following parameters (marked with red arrows):

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png)

You should get back over 50,000 hits from the combined results of all 12 human CASc domains. Complete records can be download from the BLAST results page but it's easier to filter in DatabaseBuddy, so download the CSV hit-table instead:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png)

Rename the file to something a little more meaningful.

```bash
$: mv /path/to/Downloads/<name of your file> ./hsap_casc_blast.csv
```

### Step 3: Filter BLAST hits
We can now pull out the accession numbers of all our hits using UNIX commands and a regular expression:

```bash
$: cut -f2 -d "," hsap_casc_blast.csv | \
awk 'match($0,"[NX]P_[0-9]+(.[0-9]+)?") {print substr($0,RSTART,RLENGTH)}' | \
sort | uniq > hsap_casc_blast_accns.txt
```

Finally, load the accessions up in DatabaseBuddy so we can have a better look at what we found.

```
$: databasebuddy hsap_casc_blast_accns.txt

DbBuddy> sort organism

DbBuddy> show 100
```

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png)

Many of the records are alternate splice variants/isoforms, which is not super useful to us. Let's filter out everything except the primary variants, as well as anything marked as partial or LOW QUALITY.

```bash
DbBuddy> remove "[iI]soform (X1[0-9]|X[2-9])" "[iI]soform (1[0-9]|[2-9])" "[iI]soform [b-zB-Z]"

DbBuddy> remove "LOW QUALITY PROTEIN" "partial"

```

This leaves just under 3,000 sequences.

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png)

Once again, fetch the records and save them in GenBank format:

```bash
DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write refseq_casps.gb

DbBuddy> quit

```

### Step 4: Expand taxonomic coverage of CASc containing proteins 
When you installed RD-MCL, it came pre-packaged with another program called `split_gb_by_taxa`. Use it now to visualize the taxonomic distribution of the records you just curated:

```bash
$: split_gb_by_taxa refseq_casps.gb -l 3

Eukaryota    2960
 |Metazoa    2960
 | |Echinodermata    43
 | | |Eleutherozoa    43
 | |Porifera    32
 | | |Demospongiae    32
 | |Platyhelminthes    8
 | | |Trematoda    8
 | |Hemichordata    17
 | | |Enteropneusta    17
 | |Placozoa    1
 | | |Trichoplax    1
 | |Cnidaria    82
 | | |Anthozoa    60
 | | |Hydrozoa    22
 | |Chordata    2016
 | | |Craniata    1959
 | | |Cephalochordata    42
 | | |Tunicata    15
 | |Ecdysozoa    611
 | | |Scalidophora    4
 | | |Nematoda    16
 | | |Arthropoda    591
 | |Lophotrochozoa    150
 | | |Annelida    7
 | | |Brachiopoda    46
 | | |Mollusca    97
Bacteria    1
 |Proteobacteria    1
 | |Alphaproteobacteria    1
 | | |Rhizobiales    1
```

Of the 2961 records, 2550 (~86%) are coming from the Craniata and Arthropoda. This isn't hugely surprising given the current biases in our public sequencing efforts, but we might be missing sequences because our starting seed samples were human. Let's grab a set of caspases from representative species in each Phylum listed above so we can blast RefSeq one more time (repeat the following steps for each Phylum, choosing a species with a reasonable number of sequences):

```bash
$: seqbuddy refseq_casps.gb --keep_taxa Echinodermata | split_gb_by_taxa -l 0

Eukaryota    43
 |Metazoa    43
 | |Echinodermata    43
 | | |Eleutherozoa    43
 | | | |Asterozoa    10
 | | | | |Asteroidea    10
 | | | | | |Valvatacea    10
 | | | | | | |Valvatida    10
 | | | | | | | |Acanthasteridae    10
 | | | | | | | | |Acanthaster    10
 | | | | | | | | | |planci    10
 | | | |Echinozoa    33
 | | | | |Echinoidea    33
 | | | | | |Euechinoidea    33
 | | | | | | |Echinacea    33
 | | | | | | | |Echinoida    33
 | | | | | | | | |Strongylocentrotidae    33
 | | | | | | | | | |Strongylocentrotus    33
 | | | | | | | | | | |purpuratus    33

$ seqbuddy refseq_casps.gb --keep_taxa planci >> subset_casp_seeds.gb

```

For this example, the following species were chosen:

**Phylum**      | **Species**                | **# Seqs**
--------------- | -------------------------- | ----------
Echinodermata   | *Acanthaster planci*       | 10
Porifera        | *Amphimedon queenslandica* | 32
Chordata        | *Ciona intestinalis*       | 15
Lophotrochozoa  | *Lottia gigantea*          | 9
Cnidaria        | *Nematostella vectensis*   | 4
Platyhelminthes | *Opisthorchis viverrini*   | 3
Hemichordata    | *Saccoglossus kowalevskii* | 17
Ecdysozoa       | *Caenorhabditis elegans*   | 9
Placozoa        | *Trichoplax adhaerens*     | 1

NOTE: To get *C. elegans*, you will need to pipe the result of `--keep_taxa` on the genus name to another call on the species name, because there is a species of *Drosophila* that is also called *elegans* 

`$: seqbuddy refseq_casps.gb --keep_taxa Caenorhabditis | seqbuddy --keep_taxa elegans >> subset_casp_seeds.gb`

Although most of these 100 records already have a CASc domain annotated, not all of them do and maybe we don't want to rely on previous annotations. Once again, we can turn to BuddySuite and UNIX to extract out the sequences we are interested in.

```bash
$: seqbuddy subset_casp_seeds.gb -li | \
xargs -I{} sh -c "seqbuddy subset_casp_seeds.gb -pr {} | \
seqbuddy -dm > temp; seqbuddy hsap_casps.gb -pr NP_001177945.2 | \
seqbuddy -efs CASc >> temp; alignbuddy temp -ga clustalo -q | \
alignbuddy -efs CASc | \
alignbuddy -dr NP_001177945.2 -q >> CAScs.gb"; rm temp
```

There's a lot going on in the previous example, so let's walk through it piece-by-piece:

**Command** | **Explanation**
----------- | ------------
`seqbuddy subset_casp_seeds.gb -li` &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;| Generate a list of all the sequence IDs in our subset
`xargs -I{} sh -c` | Iteratively apply everything contained inside the following quites to each sequence ID (which is injected into the curly braces ({})
`seqbuddy subset_casp_seeds.gb -pr {}` | Pull out next the full record out of the subset
`seqbuddy -dm > temp;` | Delete all metadata and redirect the sequence into a temporary file
`seqbuddy hsap_casps.gb -pr NP_001177945.2` | Pull out a specific reference human caspase gene
`seqbuddy -efs CASc >> temp;` | Extract the CASc domain and append to the temporary file
`alignbuddy temp -ga clustalo -q` | Create an alignment between the two sequences in the temporary file
`alignbuddy -efs CASc` | Extract the region of the alignment that contains the CASc domain
`alignbuddy -dr NP_001177945.2 -q >> CAScs.gb;` | Delete the human record and append to an output file
`rm temp` | Tidy up the temporary file

Now run these sequences through BLASTP, just as we did for the human CASc domains, and process the results in exactly the same way.

The final output has the following taxonomic distribution:

```bash
$: split_gb_by_taxa refseq_casps.gb -l 3


```

### Step 5: Select sequences for RD-MCL
So approximately XXX more sequences were recovered. 


### Step 6: Run RD-MCL


### Step 7: Visualize RD-MCL results


### Step 8: Assign orthogroup names


### Step 9: Assign the sequences not included in RD-MCL to the correct orthogroups



[//]: # (A tree with the CASc domain may place two genes very closely together, but their other domains would push them far apart.) RID-T92YEB5F014

TBVDYKHG014