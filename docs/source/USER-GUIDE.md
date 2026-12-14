# XChemAlign User Guide

XChemAlign (XCA) is a small suite of tools for preparing PDB models for loading into [Fragalysis](https://fragalysis.diamond.ac.uk/) to assist and simplify analysis of ligand-bound crystallographic data:

* It formalises sites and packing artefacts across crystal forms and conformations, aligning models, maps and artefacts to common origins for each binding site.
* It handles model updates and multiple repeat experiments (e.g. to resolve stereochemistry).
* It allows for fast release cycles through supporting incremental updates.
* It assists efficient curation of auto-identified features, by running fast and on the minimal set of files in any given iteration.

Beyond these technical functions, XCA’s greatest strength is its ability to facilitate the rapid and efficient sharing of vast amounts of data with collaborators. Running XCA for the first time can seem daunting as there are numerous interlocking parts that all need to be right at the same time for the full process to work. Using this user guide should make this process more streamlined. Outlined below are some key XCA concepts:
- You need to tell XCA how various crystal forms pack the biologically relevant conformations - captured in a file called `assemblies.yaml`.
- You need to tell XCA where all the data files are, which things to actually align or ignore, what additional things should be called once it's been stacked together. This happens in a file called `config.yaml`.
- XCA helps you with data versioning: which data are new, which are updates, which existing data are wrong and should be hidden.
- XCA will flush out inconsistencies; as crystallographic data is infinitely diverse, things may go wrong in unexpected ways. Expect to deep-dive into your data! Chances are you may need help from experienced users (the XChem and OpenBind teams can always help via [Slack](https://xchem-workspace.slack.com/archives/C02RCMA6S0Z)).
- XCA allows you to set up very complex labelling and manage compound IDs for Fragalysis.
- Uploading data to the Fragalysis "staging" server allows you to check visually whether XCA performed as expected. Its not uncommon to spot problems once the data is uploaded to Fragalysis for visual inspection. This inevitaby means you may need multiple attempts, including rerunning XCA or fixing other files.
- Once you're comfortable you;ve got everything right, you'll send your upload to the Fraglysis "production" server. **Your data does not need to be perfect** - there are always opportunities to fix files, re-align and re-upload at a later date!

---

## Getting started

XCA is typically run on the Diamond file system. If you have user access you can run this in a terminal either on site using a workstation, or remotely via NoMachine. To install and use NoMachine follw the [instructions here](https://www.diamond.ac.uk/Users/Experiment-at-Diamond/IT-User-Guide/Not-at-DLS/Nomachine.html).

There are a few specific steps to get XCA up and running:
1. [**Enable**](#enabling-the-xchemalign-environment) the XChemAlign environment
2. [**Declare**](#declaring-things) a few things about your data in two structured files in `yaml`
3. [**Collate**](#collating-files) your files in a specific directory structure using `collator`
4. [**Align**](#aligning-everything) all binding sites to common origins using `aligner`
5. [**Release**](#upload-to-fragalysis) the data to Fragalysis
6. [**Re-release**](#creating-subsequent-versions) additional data

If you won't be running this at Diamond, you will first have to set up your environment and copy over files. See the [instructions here](#non-diamond-instructions)
If someone has told you to use the "staging" deployment of XCA, follow [the instructions in the "staging deployment" section](#staging-deployment).

If you're having issues getting XCA to work, we have put together a list of [common errors](#debugging-errors)

If You're still having problems you can get in touch with the team via [Slack](https://xchem-workspace.slack.com/archives/C02RCMA6S0Z)

---

## 1. Enabling the XChemAlign environment

Uploading data from Diamond Light Source is as simple as running a few commands.

**ONLY THE VERY FIRST TIME** you must run this (the scripts below will fail and tell you).  _(It enables your linux account to read version info from the code's Git repository.)_:

```commandline
git config --global --add safe.directory /dls/science/groups/i04-1/software/xchem-align
```

**EVERY TIME** you log in to run any XChemAlign tools:

```commandline
source /dls/science/groups/i04-1/software/xchem-align/act
conda activate /dls/science/groups/i04-1/software/xchem-align/env_xchem_align
```
---

## 2. Declaring things

### 2.1. Directory structure

For XCA tools to run correctly they require a specific directory structure. To enable this, we recommend you run `collator` to create the structure automatically.

To set this up:

1. Create a working directory

```commandline
mkdir xchem-align
```

2. Run `xchemalign.collator` (If you are already in your working dir you can leave out `-d <your working dir>`)

```commandline
python -m xchemalign.collator -d <your working dir>
```

`collator` will notice that the working directory has not been initialised, creating an `upload-v3` directory with an `upload-current` symbolic link, and dummy `config.yaml` and `assemblies.yaml` files.

When running `collator` for the first time you will see something like this if the working directory needs to be
initialised:
```
Using wdir as working dir
Working dir does not seem to have been initialised - missing 'upload_current' symlink
Do you want the working dir to be initialised? (Y/N)y
Initialising working dir
INFO: initialising logging at level 0 at 2024-12-04 11:13:37.049101
INFO: Using wdir as working dir
INFO: Current data format version is 2.1
INFO: Your working environment has been set up in wdir/upload-current
INFO: In there you will find dummy config.yaml and assemblies.yaml files
INFO: You will need to edit these as described in the User Guide.
INFO: Then you can run collator like this (omit the -d argument if you are already in that directory):
      python -m xchemalign.collator -d wdir
```

Your final directory structure should look something like this:

```
working-directory / upload-current
                  / upload-v3 / upload_1
                              / config.yaml
                              / assemblies.yaml
```

> **Note**: `v3` in `upload-v3` indicates the major version of XCA that is being used. Starting in Dec 2024, XCA implemented a more formal approach to versioning and the data that it generates. XCA handles all of this automatically. If you think you're experiencing versioning issues please [read this extra information](#version-of-the-code).

---

### 2.2. The assemblies YAML

The `assemblies.yaml` file tells XChemAlign how the protein chains in your crystal structures are organised into biological assemblies and how those assemblies occur in each crystal form.

This information is used by XChemAlign when aligning structures from different crystal forms. In particular, it allows XChemAlign to distinguish between the **biological assembly** of a protein and the **individual copies** of that assembly present in a crystal structure, relative to a **reference pdb**.

An `assemblies.yaml` file contains two sections with a number of fields:
- `assemblies` — defines the **biological assembly or assemblies** present within the data to be aligned
  - `reference` — a reference PDB structure
  - `biomol` — chain identifiers used within the biological assembly definition
  - `chains` — corresponding chain identifiers in the reference PDB structure
- `crystalforms` — defines the **crystal forms** being processed, **specifying which assemblies occur in a specific space group**

> **Note**: As [mentioned above](#22-the-config-yaml), reference datasets must be specified in the `config.yaml` under `ref_datasets`, and must be found in one of the directories specified in `inputs`.

#### 2.2.1. Example 1

This simple example YAML defines a protein that is a monomer, occuring as one copy in different crystal forms:

<img src="_static/media/crystal_form_example_A.png" alt="lhs" width="800px" style="display:block; margin-left:auto; margin-right:auto;">

```yaml
assemblies:
    monomer:
        reference: model_1
        biomol: A
        chains: A
crystalforms:
    crystalform_1:
        reference: model_1
        assemblies:
            assembly_1:
                assembly: monomer
                chains: A
    crystalform_2:
        reference: model_2
        assemblies:
            assembly_1:
                assembly: monomer
                chains: A
```
This `assemblies.yaml` describes the following:
- `monomer` is the user-defined name given to the assembly containing chain `A` and has a reference structure `model_1`
- `crystalform_1` is defined using the space group from reference structure `model_1`. It contains one `monomer` assembly, corresponding to `model_1` chain `A`
- `crystalform_2` is defined using the space group from reference structure `model_2`. It contains one `monomer` assembly, corresponding to `model_2` chain `A`

> **Note**: the names `monomer`, `crystalform_1`, `crystalform_2` and `assembly_1` are user-defined identifiers. `model_*` corresponds directly to a reference PDB file. They can be changed to appropriate names for your project.

For a comprehensive explanation of the assemblies YAML keywords see the [assemblies yaml keywords](assemblies-yaml-keywords.md) documentation.

#### 2.2.2. Example 2

This next example YAML defines a protein that is a trimer, whereby the assembly contains more than one chain:

<img src="_static/media/crystal_form_example_C.png" alt="lhs" width="400px" style="display:block; margin-left:auto; margin-right:auto;">

```yaml
assemblies:
    trimer:
        reference: model_3
        biomol: A,B,C
        chains: A,B,C
crystalforms:
    crystalform_1:
        reference: model_3
        assemblies:
            trimer_assembly_A_B_C:
                assembly: trimer
                chains: A,B,C
```
This `assemblies.yaml` describes the following:
- `trimer` is the user-defined name given to the assembly containing chains `A`,`B` and `C`, and has the reference structure `model_3`
- `crystalform_1` is defined using space group from reference structure `model_3`. It contains one `trimer` assembly, corresponding to `model_3` chains `A`, `B` and `C`

#### 2.2.3. Example 3

The following example YAML defines a protein that is a monomer, occuring as either one or two copies in different crystal forms:

<img src="_static/media/crystal_form_example_B.png" alt="lhs" width="800px" style="display:block; margin-left:auto; margin-right:auto;">

```yaml
assemblies:
    monomer:
        reference: model_1
        biomol: A
        chains: A
crystalforms:
    crystalform_1:
        reference: model_1
        assemblies:
            assembly_1:
                assembly: monomer
                chains: A
    crystalform_2:
        reference: model_2
        assemblies:
            assembly_1:
                assembly: monomer
                chains: A
            assembly_2:
                assembly: monomer
                chains: B
```

This `assemblies.yaml` describes the following:
- `monomer` is the user-defined name given to the assembly containing chain `A` and has a reference structure `model_1`
- `crystalform_1` is defined using the space group from reference structure `model_1`. It contains one `monomer` assembly, corresponding to `model_1` chain `A`
- `crystalform_2` is defined using the space group from reference structure `model_2`. It contains two `monomer` assemblies, corresponding to `model_2` chains `A` and `B`

Despite there being two assemblies in `crystalform_2`, only a **single assembly** is needed as XCA will map chains `A` and `B` in `crystalform_2` onto chain `A` from the reference assembly `monomer`.

#### 2.2.4. Example 4
This example YAML defines a protein that is a dimer with multiple crystal forms and assemblies. The first crystal form has a dimeric assembly consisting of two chains `A` and `B`. The second crystal form contains dimeric assemblies that are inhibited by a single chain from a neighbouring dimer, making a functional assembly consisting of three chains `A`, `B` and `C`. Here XCA can map crystal forms to **two assemblies**:

<img src="_static/media/crystal_form_example_D.png" alt="lhs" width="800px" style="display:block; margin-left:auto; margin-right:auto;">

```yaml
assemblies:
    dimer:
        reference: model_4
        biomol: A,B
        chains: A,B
    dimer_inhibited:
        reference: model_5
        biomol: A,B,C
        chains: A,B,C
crystalforms:
    crystalform_1:
        reference: model_4
        assemblies:
            dimer_assembly_A_B:
                assembly: dimer
                chains: A,B
    crystalform_2:
        reference: model_5
        assemblies:
            dimer_assembly_A_B:
                assembly: dimer
                chains: A,B
            dimer_inhibited_assembly_C_D_A:
                assembly: dimer_inhibited
                chains: C,D,A
            dimer_inhibited_assembly_E_F_B:
                assembly: dimer_inhibited
                chains: E,F,B
```
This `assemblies.yaml` describes the following:
- `dimer` is the user-defined name given to the assembly containing two chains `A` and `B`, and has the reference structure `model_4`
- `dimer_inhibited` is the user-defined name given to the assembly containing three chains `A`, `B` and `C`, using the reference structure `model_5`
- `crystalform_1` is defined using the space group from reference structure `model_4`. It contains one `dimer` assembly, corresponding to `model_4` chains `A` and `B`
- `crystalform_2` is defined using the space group from reference structure `model_5`. It contains one `dimer` assembly, corresponding to `model_5` chains `A` and `B`. It also contains two `dimer_inhibited` assemblies. Here, dimer `CD` is inhibited by chain `A` in dimer `AB`, so corresponds to `model_5` chains `C`, `D`, `A`. Dimer `EF` is inhibited by chain `B` in dimer `AB`, so corresponds to `model_5` chains `E`, `F`, `B`.

By using **two assemblies**, XCA will map assemblies independently allowing different assembly definitions to be represented within the same crystal form. In this example, the `dimer` and `dimer_inhibited` crystal form assemblies are mapped to their corresponding reference chains in `model_5` with two separate instances of the `dimer_inhibited` crystal form assembly, allowing XCA to account for different structural states or compositions within the same crystal form.

---

### 2.3. The Config YAML

Next we need to declare things using the `config.yaml` and `assemblies.yaml` files.

The `config.yaml` defines what data to collect for collation. This includes raw crystallographic data, PanDDA data and ligand information:

```yaml
# DO NOT USE TABS FOR THE WHITESPACE!

target_name: Mpro                              # The name of your target. If adding to data already on Fragalysis, use the fragalysis target name

base_dir: /                                    # All _inputs_ are relative to this directory. This is usually '/' (certainly at Diamond)

ref_datasets:                                  # List of datasets with reference conformations; these get aligned to every canonical site
  - Mpro-IBM0045                               # You generally want at least one for each major class of conformation
  - Mpro-IBM0175                               # Provide here the crystal ids as they appear in the model_building or reference directories

panddas_missing_ok: [ Mpro-x0089, Mpro-x0211 ]    # Crystals for which XCA should ignore that event maps are missing.
mtz_missing_ok: [ Mpro-x0090 ]                    # Crystals that are allowed to have no MTZ file.

inputs:                                        # The datasources to collate

  - dir: dls/labxchem/data/2020/lb27995-1      # The visit directory; assumes processing/analysis/model_building is present
                                               # Path is relative to 'base_dir'

       type: model_building                    # "model_building" indicates this is Diamond XChem data

       code_prefix: m                          # prepend "m" to the code, e.g. mx0325a (instead of x0325a)  (ignored by XCA)

       code_prefix_tooltip: MERS structures    # for fragalysis to display in the tooltip for short code (ignored by XCA)

       soakdb: processing/database/soakDBDataFile.sqlite  # Optional path to the soakdb database relative to 'dir'. Defaults to processing/database/soakDBDataFile.sqlite

       exclude: [Mpro-IBM0057, Mpro-IBM0108]   # Optional. Datasets to be ignored (e.g. if buggy)

       covalent: true                          # Optional. Display covalent bonds in Fragalysis. Omit if no covalent bonds are present

       panddas_event_files:                    # List event csv tables written by pandda_inspect for all pandda runs. Path is relative to 'dir'
         - processing/analysis/panddas/analyses/pandda_inspect_events.csv  

       sequences:                              # Use FASTA format files to define the protein sequences
        dir: processing/analysis/sequences     # Path is relative to 'dir'
        default: default.fa                    # This sequence will be used unless the crystal is defined as a variant
        variants:
          - sequence: 2-chain.fa               # Individual crystals can have a different FASTA sequence
            crystals:                          # If you have no variants, delete all lines to do with variants as opposed to being left blank
              - Mpro-x5226
              - Mpro-x5398


  - dir: dls/labxchem/data/lb32633/lb32633-6/processing/analysis/additional_pdbs_forXCA
    type: manual                               # "manual" indicates this is a non-diamond dataset. Each pdb file (cif) and corresponding .mtz file are put in this dir.

extra_files_dir: path/to/extra_files           # Optional. This directory is where your extra files are located. Defaults to extra_files in the current version directory
```
Note that the `extra_files_dir`, `soakdb`, `exclude`, `panddas_missing_ok` and `mtz_missing_ok` items are optional, either
having sensible default values or not necessarily needing values.

Any datasets you specify in the `config.yaml`, including as references in `ref_datasets` must be found in one of the directories specified in `inputs`.

Working with YAML files can be difficult at first. Free tools such as [yamlchecker.com](https://yamlchecker.com) may help you learn and check the syntax.

Below further explains some of the `config.yaml` fields. If You're having issues please the team via [Slack](https://xchem-workspace.slack.com/archives/C02RCMA6S0Z). For a comprehensive explanation of the YAML configuration and keywords see the [config yaml keywords](config-yaml-keywords.md) documentation.

#### 2.3.1. Data types

There are two types of data inputs that can be specified for XCA, `model_building` and `manual`

##### model_building

Inputs that are of type `model_building` come from Diamond and have a corresponding SoakDB file. When XCA is run the SoakDB files is inspected
and, by default, crystals of the following status are considered:

* 4 - CompChem ready
* 5 - Deposition ready
* 6 - Deposited

If you want to use a different set of statuses then add something like this to your `config.yaml`:
```
statuses:
  - 5
  - 6
```

Also, this status is considered so that crystals in previous upload versions can be deprecated:

* 7 - Analysed & Rejected

> **Note**: status 7 is always fetched so that deprecated entries can be identified. You do not need to specify it if
you are using a `statuses` section as described above. There was previously a mechanism to manually override the status of any crystal. This feature has now been removed.
Instead you should set the status in SoakDB to `7 - Analysed & Rejected`.

##### manual

Additional non-diamond datasets can be specified as an input of type `manual`. See the end of the above example.
The dir specified is relative to `base_dir`. In that directory you place the PDB file, the ligand CIF file, and any
corresponding MTZ file, with the same base name and the .pdb and .mtz extensions. The base name is used for the name of the crystal (and is the
name that will be used in Fragalysis, so choose sensible names here).

The PDB and ligand CIF files are mandatory, and can be downloaded from [RCSB](https://www.rcsb.org/). Ligand CIFs can
be downloaded from [here](https://www.rcsb.org/downloads/ligands). Check that the ligand name is the same in the PDB
and CIF files. XCA uses the ligand name from the CIF file to identify the ligand in the PDB.

For instance, if your directory contains this:

* 1ABC.pdb
* 1ABC.mtz
* 1ABC.cif
* 5XYZ.pdb
* 5XYZ.cif
* random.txt

then 2 crystals will be processed and given the names 1ABC and 5XYZ. The second will not have a MTZ file and the file
`random.txt` and any subdirectories are ignored.

> **Note**: currently the ligand name in the PDB MUST be LIG, even if it is something different in the downloaded files.

#### 2.3.2. Code Prefix

`code_prefix` and `code_prefix_tooltip` are fields that allow you to distinguish this uploaded dataset.
For example you may use `code_prefix` to specify a crystal construct. `code_prefix_tooltip` should be a string
explaining the meaning of the prefix, this will be displayed in Fragalysis.
`code_prefix` is necessary for inputs or type `model_building`, but can be an empty string: `""`.
For inputs of type `manual` it is not needed as the names of the PDB files are used for display in Fragalysis.

#### 2.3.3. Covalent ligands

The Fragalysis UI uses different molecules for displaying the protein and the ligand. This means it cannot render the
bond for a covalent ligand. As a workaround for this XCA tag 2.1.7 (October 2024) introduced a feature where the
protein atom (typically the sulphur of a cysteine) is grafted onto the ligand molecule. This means that in the
Fragalysis UI the sulphur atom is present twice at exactly the same location (once for the protein, once for the
grafted ligand). This gives the impression of the covalent bond being present, but this is a slight illusion.

For this to happen the PDB file that is the input to XCA must contain `LINK` header records that define the covalent
bond. For instance:
```
LINK         SG  CYS A 110                 C7  LIG A 201     1555   1555  2.21
```
This states that there is a covalent bond between the SG of CYS 110 in chain A and the C7 atom of the residue named LIG,
which has a residue number of 201. The order of the atoms in the line does not matter (the LIG section can be first and
the CYS section second), but the syntax MUST conform with the PDB file specification (see
[here](https://www.wwpdb.org/documentation/file-format-content/format33/sect6.html#LINK)).

XCA looks for all `LINK` records, selects only those involving the relevant ligand residue number (201 in the above
example) and grafts the protein atom onto the ligand for each record (of course, usually there will only be a single
one for each ligand).

IMPORTANT: to enable this covalent ligand functionality you need to add this to your `config.yaml` file:
```
covalent: true
```

#### 2.3.4. Sequence information

In order to generate files for PDB deposition we need to specify the protein sequences.
For each `type: model_building` section you must define the protein sequence information using a section like this:

```yaml
     sequences:
      dir: processing/analysis/sequences
      default: default.fa
      variants:
      - sequence: 2-chain.fa
        crystals:
        - A71EV2A-x5226
        - A71EV2A-x5398
```

This states that the sequence information is defined in FASTA format files. If all chains have the same sequence then
you only need to define the `default` and that will be used for all. If some sequences are different of there are
multiple chains (see below) then you will need to define and appropriate `variant` and state which crystals correspond
to that variant.

> **Note**: If you only have one sequence with no variants, all lines to do with variants should be deleted as opposed to left blank.

The title of the FASTA record is used to define:
1. the entity ID
2. the chain  name

Example sequence files could look like this (FASTA format):

For a monomer with one chain - one entity (A), one chain (A)
```
> A A
ADFGHKLQWERTYIPCVNM
```

For a homodimer - one entity (A), two chains (A + B)
```
> A AB
ADFGHKLQWERTYIPCVNM
```

For a heterodimer - two entities (A + B), two chains (A + B)
```
> A A
ADFGHKLQWERTYIPCVNM
> B B
MNVCLKHGGFDSAQWERTYIPGGHK
```

The sequence and entity names must match those names in the corresponding PDB and/or MMCIF files.

If this information is found and is valid the sequences will be used:
1. in defining the sequence(s) for the PDB deposition MMCIF files
2. (at a later phase) in adding SEQRES records to the crystallographic and aligned files used by Fragalysis


#### 2.3.5. Extra files

There is support for adding arbitrary extra files to the upload. These files are not used by Fragalysis but
will be added to any downloads from Fragalysis.

To add these either create a `extra_files` directory in your version directory (e.g `upload-v3`) or if they are located
elsewhere specify this location with the `extra_files_dir` option in the config file. These files will be copied to your
`upload_?` dir and included in the upload.

Some `extra_files` are generated automatically for you. These comprise:

##### compounds_auto.csv

This contains compound identifiers for each crystal (same as the `compound_code` property in the output metadata).
Current data looks like this:

```
xtal,compound_code
Target-x0270,Z100643660
Target-x0281,Z1041785508
Target-x0289,Z104492884
Target-x0294,Z1079168976
```

Additional identifiers might be added in the future if they can be made accessible.

The expectation is that you can create a corresponding `compounds_manual.csv` file that contains identifiers that you
curate. The `compounds_auto.csv` file will be regenerated every time XCA is run. Your `compounds_manual.csv` file will
need to be manually updated. By keeping these files separate there is no risk of your manual curation being overwritten.
Your `compounds_manual.csv` file should follow the same syntax as the `compounds_auto.csv` with a header line and the
first column being the crystal name.

We expect that a future version of Fragalysis will make these additional identifiers (compound aliases) visible in the
UI. For now, they just appear in the downloaded files.

---
### 2.4. Minimal simple example

This example illustrates only the minimal required configuration.
You will probably need to use additional configuration features, but this should help you understand the basics.

The example is contained in the file [`example-simple.tgz`](../../example-simple.tgz). Expand this file using:

```commandline
tar xvfz example-simple.tgz
```

Take a look at the two configuration files which are:

* example-simple/wdir/config.yaml
* example-simple/wdir/assemblies.yaml

You can run XChemAlign with this data using the instructions in the example-simple/README.txt file.

---

## 3. Collating files

Once all of the above has been set up, the next step is to collate your data. This process analyses your crystallographic data, PanDDA events, and ligand files and automatically determines the links between them.

```commandline
python -m xchemalign.collator -d <your working dir>
```

If you are already in your working dir you can leave out the `-d <your working dir>` bit.

If your working dir has not already been initialised then this will be done for you.
Once complete create the `config.yaml` and `assemblies.yaml` as described above and run collator again.
Collator will now prepare your files ready for alignment.

>**Note**: collation can take a long time, please be patient.

---

## 4. Aligning everything

The next step is performing local alignments of your ligand bound models and their associated crystallographic maps.

```commandline
python -m xchemalign.aligner -d <your working directory>
```

Again, skip the `-d <your working directory>` bit if you are already in that dir.

>**Note**: the aligner can take an even longer time, please be patient.

### Re-running the aligner

The aligner needs a version directory with no aligner output in it. If the latest `upload_N` directory already contains
output from an earlier run, including one that failed part way, the aligner lists it and asks whether to delete it:

```text
Delete these and run aligner? [y/N]
```

Answer `y` to delete the old output and run the aligner again. Any other answer stops the aligner without deleting
anything. Only aligner output in the latest `upload_N` directory is deleted. The collator output, your `config.yaml` and
`assemblies.yaml`, and earlier `upload_*` directories are kept, so there is no need to run the collator again.

To delete the old output without being asked, use the `--delete-existing` option:

```commandline
python -m xchemalign.aligner -d <your working directory> --delete-existing
```

The option is required when there is no terminal to answer from, such as in a Slurm job. Without it the aligner stops
with an error.

### 4.1 Using the Slurm cluster

When aligning a large number of datasets (100+) at Diamond, the aligner job can fail with a `MemoryError`. To overcome this, `xchemalign.aligner` can be run on the Diamond Slurm cluster *Wilson* using a simple bash script.

---

#### Creating the submission script

Using a text editor, create `aligner.sh` in your working directory. For example, using Vim:

```bash
vim aligner.sh
```

This will open a blank window. Press `i` to enter insert mode and paste the following script (replace the working directory path as appropriate):

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --time=20:00:00
#SBATCH --partition=cs05r
#SBATCH --job-name=xchemalign_aligner
#SBATCH --output=xchemalign_aligner.out
#SBATCH --error=xchemalign_aligner.err

source /dls/science/groups/i04-1/software/xchem-align/act
conda activate /dls/science/groups/i04-1/software/xchem-align/env_xchem_align
python -m xchemalign.aligner -d /path/to/your/working/directory
```

Alternatively, if you are uploading to **staging**, use:

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --cpus-per-task=40
#SBATCH --time=20:00:00
#SBATCH --partition=cs05r
#SBATCH --job-name=xchemalign_aligner
#SBATCH --output=xchemalign_aligner.out
#SBATCH --error=xchemalign_aligner.err

source /dls/science/groups/i04-1/software/xchem-align-staging/act
conda activate /dls/science/groups/i04-1/software/xchem-align-staging/env_xchem_align
python -m xchemalign.aligner -d /path/to/your/working/directory
```

A Slurm job cannot answer questions, so to re-run the aligner over its own earlier output add `--delete-existing`
to the `python` line (see [Re-running the aligner](#re-running-the-aligner)).

To save and quit Vim, press `:` then type `wq`. To quit without saving, use `:q!`.

#### Submitting the job

Open a new terminal and log into the cluster:

```bash
ssh wilson
```

You will be prompted for your password. This connects you to the head node—**do not process data here**, as jobs may be stopped to ensure fair usage.

Navigate to your working directory and submit the job:

```bash
sbatch aligner.sh
```

#### Monitoring jobs

To check the status of your jobs:

```bash
watch -n 2 squeue -u <your_fedid>
```

This updates every 2 seconds and shows all jobs running under your Fed ID. Press `Ctrl+C` to exit.

Once the job is running, you can safely log out using `exit`. The job will continue running in the background, and output files will appear in your working directory.

#### Useful commands

| Command                      | Description                                      |
|-----------------------------|--------------------------------------------------|
| `squeue -u <fedid>`         | List running jobs for a user                     |
| `watch -n 2 squeue -u <fedid>` | Continuously monitor jobs (updates every 2 s) |
| `scancel <jobID>`           | Cancel a job                                     |

More information:  
[Processing Data on the Cluster](https://www.diamond.ac.uk/Instruments/Mx/Common/Common-Manual/Data-Analysis/Processing-on-the-Cluster.html)

> **Note:** running jobs on the cluster may still take a long time — please be patient.

---

## 5. Upload to Fragalysis

[Fragalysis](https://fragalysis.readthedocs.io/en/latest/) is a powerful web-based interface used to easily visualise, analyse, and curate experimental and virtual fragment-screening data from inside your browser.

There are two live versions of Fragalysis, **staging** and **production**. Staging is used for testing and is in constant development, therefore it may be buggier and/or have new features with respect to production which is the stable and public deployment. You should typically always test if your upload works first in staging. Once you have verified that the data has been uploaded correctly you can upload to production.

>**Note**: data in staging is **"at risk"** as we may have to wipe the data occassionally for development reasons. Please do not intend to use staging for long term data storage.

### 5.1. Uploading with the XCA uploader tool

First to log in to Fragalysis and authenticate and log in with your FedID:

* Staging: https://fragalysis.xchem.diamond.ac.uk/viewer/react/landing
* Production: https://fragalysis.diamond.ac.uk/viewer/react/landing

The preferred way to upload data to Fragalysis is using the uploader tool in XChemAlign. Once you've logged in, you can obtain the authentication token from:

* Staging: https://fragalysis.xchem.diamond.ac.uk/api/token/
* Production: https://fragalysis.diamond.ac.uk/api/token/

Then run the upload command:

```commandline
python -m xchemalign.uploader -u <fragalysis url> -p <proposal number> -t <token>
```

This will find the latest upload directory, compress it to a tarball, and then upload it to the given URL. If the tarball already exists, the compression step can be skipped by specifying either
`-d` or `-c <path to custom tarball>` parameters. Instead of a full URL, a stack nickname can be used, if defined in the environment. To see the nicknames available, use the help command:

```commandline
python -m xchemalign.uploader -h
```

>   **Note**: You can only upload data against proposals that you are a member of.
    Fragalysis does this using an _Authenticator_ service that checks your membership
    using Diamond's proposal database. Fragalysis refers to _proposal numbers_ as
    **Target Access Strings** (TAS for short), which must consist of a proposal _code_,
    a _number_, and a _visit_ (_session number_). As an example, a TAS for the `sw` code,
    proposal `12345`, and visit `1` would be `sw12345-1`. Fragalysis might also
    be configured to limit the _codes_ that you can use. For a more on TAS
    strings, and help understanding any problems you might have, refer to the
    Fragalysis [Target Access Strings] page on **ReadTheDocs**.

[target access strings]: https://fragalysis.readthedocs.io/en/latest/api.html#target-access-strings

### 5.2. Uploading using the API endpoint

An alternative is to use the API endpoint directly. For this you need to generate the gzipped tar file and manually upload the data. Move into your version dir and run this command
(updating it for the specific upload version and target name):

```
tar cvfz <target_name>.tgz upload_1
```

Change `upload_1` to whatever your current upload is.


The gzipped tar file can then be uploaded to Fragalysis via:

* Staging: https://fragalysis.xchem.diamond.ac.uk/api/upload_target_experiments/
* Production: https://fragalysis.diamond.ac.uk/api/upload_target_experiments

The target access string will be the name of your proposal in UAS/ISpyB. Any Fed ID with access to your proposal will be able to see your data. If you have a private/closed data set, this means only logged in users with access configured via UAS will see your target dataset.

Attach the `.tgz` archive by clicking the 'Choose file' button. After clicking 'POST' you will see a URL which you can append to https://fragalysis.xchem.diamond.ac.uk/ (or https://fragalysis.diamond.ac.uk/ for production) to track the progress of the upload.

### 5.3. Forcing structures into an upload

By default the collator decides each crystal's status by comparing the SHA256 of its PDB file against the previous
version: if the PDB is unchanged the crystal is marked `unchanged` and is left out of the next upload (it keeps its
previous version in Fragalysis and is not re-aligned).

Sometimes something that matters changes without the PDB file changing — for example an edit to `assemblies.yaml`. In
that situation you can force all otherwise-`unchanged` crystals to `superseded` status for a single run so that they are
re-processed and included in the next upload:

```
python -m xchemalign.collator -d <working_dir> --force-superseded
```

This flag applies only to the run in which it is given. Crystals that are `new` remain `new`, and crystals that have
been rejected in soakDB remain `deprecated`.

## 6. Creating subsequent versions

When you have new or updated data you need to create a new version of the upload.
The data in `upload_1` must remain. Create a new directory named `upload_2` in the same place, update your
`config.yaml` to reflect the changes (or alternatively use names like `config_1.yaml` and `config_2.yaml`)
and then re-run *collator* and *aligner*. The commands will look like this:

```commandline
mkdir <path to your current version dir>/upload_2
python -m xchemalign.collator -d <your working dir>
python -m xchemalign.aligner -d <your working dir>
```

For a third version it's the same, just create and use a directory named `upload_3`.

Collator will automatically find and use the most recent version of the `upload_?` directory.
These must be named in sequence `upload_1`, `upload_2`, `upload_3` ...

When complete tar gzip the relevant `upload_?` dir and load into Fragalysis as before.
Fragalysis also only accepts uploads in the strict sequence described.

## 7. Curating compound conflicts

Fragalysis stores each compound once per proposal, identified by its stereo-aware
InChIKey. When your upload contains a compound that already exists in the proposal
but whose details differ, the server cannot know which version is correct, so it
stops and asks you. This is *compound curation*: you answer the questions in a
spreadsheet and re-run the same upload with your answers attached.

Most differences never reach you: if one side simply has a value and the other is
empty, the populated one wins automatically. You will see these reported as
`N compound(s) auto-merged` and no decision is needed. Only genuine
disagreements — both sides holding different, non-empty values — are put to you.

### 7.1 The workflow

Curation adds one round trip to a normal upload:

1. Run the upload as usual. If compounds need review, the upload **halts before
   anything is written** and a spreadsheet is saved to your current directory:

   ```commandline
   python -m xchemalign.uploader -u <fragalysis url> -p <proposal number> -t <token>
   ```

   ```
   ERROR: 40 compound(s) need curation before this upload can proceed.
   ERROR: A curation spreadsheet has been written to: /path/to/A71EV2A_curation.xlsx
   ERROR: Review it, set the decision column(s), then re-run the upload adding --curation-file /path/to/A71EV2A_curation.xlsx
   ```

2. Open the spreadsheet, make your decisions (see below), and save it as `.xlsx`.

3. Re-run the **same** upload command with `--curation-file` added:

   ```commandline
   python -m xchemalign.uploader -u <fragalysis url> -p <proposal number> -t <token> \
       --curation-file A71EV2A_curation.xlsx
   ```

Nothing is uploaded until every conflict is resolved, so it is safe to run step 1
as often as you like — it tells you what curation the data will need without
changing anything.

### 7.2 Reading the spreadsheet

The workbook has one visible sheet, **Incoming compounds**, containing a block per
compound needing a decision. Each block has its own header row followed by three
kinds of row:

| Row | Meaning |
| --- | --- |
| A numeric `id` | A compound that already exists in Fragalysis. There may be several. |
| `Incoming` | The compound in the upload you are submitting. |
| `Merge to` | Where you build a single combined compound, if you want one. |

The colours tell you what you may touch:

* **Grey** — locked. Identity columns and values that need no decision. The sheet
  is protected, so you cannot edit these by accident.
* **Yellow** — yours to fill in.
* **Light red** — only appears on a re-run: an answer the server could not accept.
  Fix the red cells and send the file back.

There is also a hidden `_curation` sheet used by the server. Leave it alone.

### 7.3 Making decisions

Every row's `action` column offers only the choices that make sense for it.

**On an existing compound row** — `KEEP` (the default) or
`DELETE`. `DELETE` is destructive and cannot be undone: that compound
row is removed from the database, its ID ceases to exist, and its own
values are lost unless you select them as the winners on the `Merge
to` row. What is *not* lost is the experimental data pointing at it —
site observations and every other reference are relinked to the
surviving compound before the row is deleted, so nothing is
orphaned. Use `DELETE` for rows that are unnecessary duplicates.

**On the `Incoming` row** — `CREATE` (the default) means add the uploaded compound
as a new one. **Clear the cell** (select it and press Delete) to say the opposite:
do not create it, treat it as the same compound as the existing row you kept. This
is how you reuse an existing compound rather than adding a near-duplicate.

**On the `Merge to` row** — leave it blank for no merge, or choose `MERGE` to fold
the whole block into one compound. When you choose `MERGE`, every yellow cell on
that row must be filled: each is a dropdown listing the values actually on offer
from the rows above, and you pick the one that wins. Cells where only one value
exists are pre-filled and locked, so you only decide where there is a genuine
disagreement. If `MERGE` is selected, all other options above are ignored and
compounds are collapsed into one.

The defaults are deliberately safe: an untouched spreadsheet means *keep every
existing compound exactly as it is, and add the incoming one alongside*. That is
always a valid answer, so you can resolve the blocks you care about and leave the
rest. It does mean an untouched sheet performs no de-duplication.

### 7.4 Worked examples

**Two rows, same molecule, different registration codes** — they are genuinely
different entities that happen to share a structure. Leave everything at its
default: both existing rows stay, and the incoming compound is added.

**The incoming compound is one you already have** — keep the existing row at
`KEEP`, and clear the `action` on the `Incoming` row. The upload links to the
existing compound and no new one is created.

**Three duplicate rows that should be one compound** — set `MERGE` on the
`Merge to` row and pick the winning value for each yellow cell. The lowest-numbered
existing compound survives with the values you chose; the others are relinked to it
and removed.

### 7.5 Re-running, and what happens if you get it wrong

If any decision cannot be applied — most often `MERGE` with a value left unchosen —
the upload halts again and a fresh spreadsheet is written to your working
directory. It contains **every** block again, not just the problem ones, and it
carries the answers you already gave. Only the cells the server could not accept
are red, so a second pass is usually a few seconds' work.

> Note: always edit and submit the newly written file, and always send the whole
  file. A block missing from the spreadsheet reaches the server with no decision
  attached and falls back to the defaults, silently discarding what you said about
  it. The file written to your working directory is complete by construction, so
  the safe habit is simply not to hand-assemble one.

Your decisions are matched to compounds by identity, not by position, so adding or
reordering rows achieves nothing. The server also re-checks the whole
reconciliation against the live database at the moment of upload rather than
trusting the spreadsheet. If the data changed in between — someone else uploaded to
the same proposal, say — the affected decision is reported and the upload is
rejected rather than being misapplied. Re-run without `--curation-file` to get a
spreadsheet that reflects the current state.

Once every conflict resolves, the upload proceeds exactly as an uncurated one.
Keep the completed spreadsheet with your upload directory: it is the only record of
the decisions you made, and you will want it if you need to explain later why two
compounds were merged.

---

## Debugging Errors

* [Reporting version of the code](#reporting-version-of-the-code)
* [Missing PanDDA Event Files Warning When You Have Event Maps](#missing-pandda-event-files-warning-when-you-have-event-maps)
* [Missing PanDDAs Event Files Warning When No Event Maps Have Been Generated](#missing-panddas-event-files-warning-when-no-event-maps-have-been-generated)
* [Multiple Reference Structures](#missing-panddas-event-files-warning-when-no-event-maps-have-been-generated)
* [Adding PDB Structures To The Alignment](#adding-pdb-structures-to-the-alignment)

If You're still having problems you can get in touch with the team via [Slack](https://xchem-workspace.slack.com/archives/C02RCMA6S0Z)

### Look at the logs

The log files created by these tools contain valuable information that you should look at.
Information is written at 3 different levels:
1. INFO - this tells you what is happening, and that it is happening as expected.
2. WARN - something you need to investigate and decide if it's a problem. It's OK to accept warnings, but not OK to ignore them.
3. ERROR - something serious went wrong, and you **must** fix this before continuing.

This is reported while running the tools but it passes through so quickly that you probably don't see them. That's why:
1. The WARN and ERROR messages are repeated at the end of the run so that you have no excuse not to look at them!
2. The log file is copied into the `upload_?` dir so that it's a permanent record of what happened (and is copied into
   Fragalysis when you load the data).

So, **DO** look at the logs after each run. Doing so will save time because it will prevent downstream errors in the
*target loader* and in *Fragalysis*.

As an example, you might see a warnings like this:
```
WARN: CIF entry RefinementCIF for <target-name>-x1234 not defined in SoakDB
```

Followed closely by:
```
WARN: 100 PDB files were found, but only 93 had corresponding CIF files
```

In this case the warnings are pretty self-explanatory, but that may not always the case (if so then let us know).

The consequence of this particular warning is that you will not get ligand files (.cif, .mol, .sdf) in your XCA output.
Is that a concern? That's for you to decide. That's why it's a **warning** not an **error**.
But to ignore it completely is an error on your part!

### Version of the code

Starting in Dec 2024, XChemAlign implemented a more formal approach to versioning the data that it generates.
A new `data_format_version` property was introduced (included in the output metadata) that describes the version of the
data that is generated. This corresponds to a major and minor version number written as major.minor (e.g. 2.3).
A change to the minor version number (e.g. 2.3 -> 2.4) means that XCA changed, but that either there were no changes to
the data that is generated or the changes are accommodated automatically.
A change to the major version (e.g. 2.3 -> 3.0) means that the data is now incompatible with previously generated data,
and you will need to regenerate all the data starting with `upload_1`, remove the current data for your target from
Fragalysis and load it again (potentially loosing some tagging information and snapshots). We try to avoid having major version
changes, but sometimes this is unavoidable.

To facilitate handling this versioning, the way XCA works has been changed, resulting in a different way you need to
setup the data for your project. You now need a *working directory* and in that directory are directories for each
major version. This might look like this:

```
working-directory / upload-current
                  / upload-v2 / upload_1
                              / upload_2
                              / upload_3
                  / upload-v3 / upload_1
```

That scenario models the case when the data model version has just changed from 2 to 3. A new directory has been created
for the v3 data and the old v2 data is still there in case you need to look at it. The `upload-current` directory is a
symbolic link to the latest version directory (e.g. `upload-v3`).

You do not need to worry too much about this as XCA will handle this for you automatically. You just need to tell it where
your `working-directory` is, or if you don't it uses the current directory. And the `working-directory` does not have to
be named `working-directory`, it can have any name.

Your actions to set this up need to be:

1. Create a working directory e.g. `mkdir xchem-align`
2. cd into it (or use the `-d` arguments when you run `collator` and `aligner`)
3. Run `collator` - it will notice that the working directory has not been initialised and will create the `upload-v?`
   directory and the `upload-current` symbolic link, and dummy `config.yaml` and `assemblies.yaml` files:

```commandline
python -m xchemalign.collator -d <your working dir>
```

If you are already in your working dir you can leave out `-d <your working dir>`.

When running `collator` for the first time you will see something like this if the working directory needs to be
initialised:
```
Using wdir as working dir
Working dir does not seem to have been initialised - missing 'upload_current' symlink
Do you want the working dir to be initialised? (Y/N)y
Initialising working dir
INFO: initialising logging at level 0 at 2024-12-04 11:13:37.049101
INFO: Using wdir as working dir
INFO: Current data format version is 2.1
INFO: Your working environment has been set up in wdir/upload-current
INFO: In there you will find dummy config.yaml and assemblies.yaml files
INFO: You will need to edit these as described in the User Guide.
INFO: Then you can run collator like this (omit the -d argument if you are already in that directory):
      python -m xchemalign.collator -d wdir
```

If you run `collator` when the major data format version has changed `collator` will offer to automatically migrate
your environment and create a new directory for the new version (the old data will still be kept). You will see
something like this:
```
Using wdir as working dir
INFO: initialising logging at level 0 at 2024-12-04 11:19:13.425034
INFO: found 2 inputs
INFO: adding input dls/labxchem/data/lb32627/lb32627-66 with 8 panddas event maps
INFO: adding input reference
INFO: collator:  Namespace(dir='wdir', log_file=None, log_level=0, validate=False, no_git_info=True)
INFO: version is 2
INFO: reading metadata for version 1
INFO: reading metadata for version wdir/upload-current/upload_1 wdir/upload-current/upload_1/meta_collator.yaml
INFO: setting version dir to upload_2
INFO: found 1 metadata files from previous versions
INFO: Data format versions: current=3.0 previous=2.2
ERROR: Old upload version found that is incompatible with this version of XCA
Do you want an environment for a new version of your data creating? (Y/N)y
INFO: migrating data for new data format version 3.0
INFO: creating new working dir wdir/upload-v3
INFO: copying config.yaml and assemblies.yaml
INFO: removing wdir/upload-current symlink
INFO: creating symlink wdir/upload-current -> wdir/upload-v3
INFO: A new directory upload-v3 for data format version 3.0 has been created and the current config.yaml and assemblies.yaml have been copied there.
      It is possible that you might need to update those files.
      The old data is in a directory named upload_v? where ? is the old version number
      Once ready you can re-run collator using the same command you just used.
```

After that just re-run your `collator` command and it will perform its work in the new directory it has created for the
current version.

If you successfully ran `collator` then the file `meta_collator.yaml` in your upload directory will contain a section like this:
```yaml
xca_git_info:
  origin_url: git@github.com:xchem/xchem-align.git
  branch: master
  sha: 4ba23bc73b89b6696d96baa80442122e975a0797
  tag: null
  dirty: false
```
This uniquely identifies the version of the code. Please report this if there is any doubt about the version being used.
If you can't run `collator` then the same info can be generated using: `python -m xchemalign.repo_info`

### Validation of config.yaml and assemblies.yaml

Since June 2025 functionality was added to check the structure of the `config.yaml` and `assemblies.yaml`.
This happens when you run `collator` and checks their contents against what is expected and will throw an error if
something strange is found.

For instance, if the indentation is wrong, or a required property is not found.
In most cases the correct action is to fix the offending file. If you think your files are valid then you
can skip this validation by adding the `--no-validate-configs` to the collator command. In doing so you will likely
just get a later error because your configuration is incorrect, so this is not strongly recommended for inexperienced users.

Once error you may see if using an old `config.yaml` is:
`Additional properties are not allowed ('output_dir' was unexpected)`.
This is because `output_dir` used to be a required property, but is no longer needed. The correct action is to remove
it from your `config.yaml`.

Another error you might see is:
`'' is not of type 'array'` which is a little cryptic, but likely means that you have specified the
`panddas_missing_ok` property, but not specified any entries in the list and it has not been specified
correctly. The action is either to remove the `panddas_missing_ok` property or to set its value to an empty list like
this:
```
panddas_missing_ok: []
```
### Multiple 'LIG' ligands in one structure

XChem tools will not work correctly if multiple molecules named `LIG` are encountered in the same structure file. You must use **ONLY ONE** `LIG` per structure and it **MUST** match its accompanying ligand cif file. Upstream of XCA refinement will fail; no MTZ files will be produced, and map information will not be written to the SoakDB database. If this happens, the following are examples of warnings you may encounter in your `config.yaml` terminal output:

```yaml
WARN: MTZ entry RefinementMTZ_latest for XXXXXXX not defined in SoakDB
WARN: 100 PDB files were found, but only 4 had corresponding MTZ files
```
If you continue to aligner, this will cause a fatal error:

```yaml
ERROR: Unexpected fatal error occurred when running aligner
joblib.externals.loky.process_executor._RemoteTraceback:
"""
Traceback (most recent call last):
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/externals/loky/process_executor.py", line 490, in _process_worker
    r = call_item()
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/externals/loky/process_executor.py", line 291, in __call__
    return self.fn(*self.args, **self.kwargs)
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 607, in __call__
    return [func(*args, **kwargs) for func, args, kwargs in self.items]
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 607, in <listcomp>
    return [func(*args, **kwargs) for func, args, kwargs in self.items]
  File "/dls/science/groups/i04-1/software/xchem-align/src/ligand_neighbourhood_alignment/update.py", line 84, in perform_all_alignments
    reference_xmap = read_xmap_from_mtz(reference_xmap_path)
  File "/dls/science/groups/i04-1/software/xchem-align/src/ligand_neighbourhood_alignment/map_alignment.py", line 573, in read_xmap_from_mtz
    mtz = gemmi.read_mtz_file(str(mtz_path))
RuntimeError: Failed to open None: No such file or directory: None
"""

The above exception was the direct cause of the following exception:

Traceback (most recent call last):
  File "/dls/science/groups/i04-1/software/xchem-align/src/xchemalign/aligner.py", line 896, in main
    a.run()
  File "/dls/science/groups/i04-1/software/xchem-align/src/xchemalign/aligner.py", line 262, in run
    new_meta = self._perform_alignments(input_meta)
  File "/dls/science/groups/i04-1/software/xchem-align/src/xchemalign/aligner.py", line 554, in _perform_alignments
    updated_fs_model = update(
  File "/dls/science/groups/i04-1/software/xchem-align/src/ligand_neighbourhood_alignment/update.py", line 596, in update
    Parallel(verbose=100, n_jobs=-1)(f for f in fs)
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 2072, in __call__
    return output if self.return_generator else list(output)
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 1682, in _get_outputs
    yield from self._retrieve()
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 1784, in _retrieve
    self._raise_error_fast()
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 1859, in _raise_error_fast
    error_job.get_result(self.timeout)
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 758, in get_result
    return self._return_or_raise()
  File "/dls/science/groups/i04-1/software/xchem-align/env_xchem_align/lib/python3.10/site-packages/joblib/parallel.py", line 773, in _return_or_raise
    raise self._result
RuntimeError: Failed to open None: No such file or directory: None
```

### Missing PanDDA event files warning when you have event maps

You may have missing datasets in your upload directory because the corresponding PanDDA event maps have not been found. The solution to this is to find the `pandda_inspect_events.csv` file corresponding to the PanDDA in which the structure was modelled and add it to the config.yaml.

```yaml
# config.yaml
# DO NOT USE TABS FOR THE WHITESPACE!
target_name: Mpro  # The name of your target. If you already have data on Fragalysis it should be the 'target' name that
                   # it appears under
base_dir: /some/path/to/test-data/inputs_1  # The directory that inputs are relative to. For users at
                                            # Diamond this should be set to '/'
...
inputs:  # The datasources to collate
  - dir: dls/labxchem/data/2020/lb27995-1   # The target directory. This will pull data from
                                            # 'dir/processing/analysis/modeL_building'. This is relative to 'base_dir'.
    type: model_building  # This will always be model_building unless you have datasets from the pdb you want to align
                          # which is an advanced topic not covered here.
    code_prefix: m                          # prepend "m" to the code, e.g. mx0325a (instead of x0325a)  (ignored by XCA)
    code_prefix_tooltip: MPro structures
...
    panddas_event_files:  # The paths to the inspect tables of the PanDDAs used to model the bound state.
    - processing/analysis/panddas/analyses/pandda_inspect_events.csv  # Again these are relative to 'dir'.
    - processing/analysis/panddas_2/analyses/pandda_inspect_events.csv # Structures now come from more than one PanDDA so add additional csv!
```

### Missing PanDDA event files warning when no event maps have been generated

You may have refined structures that do not have PanDDA event maps, for example because you are working with follow up compounds for which the electron density is clear in conventional maps. By default XCA will warn you that this is a problem, however you can override this behaviour by setting the panddas_missing_ok key to the config.

```yaml
# config.yaml
# DO NOT USE TABS FOR THE WHITESPACE!
target_name: Mpro  # The name of your target. If you already have data on Fragalysis it should be the 'target' name that
                   # it appears under
base_dir: /some/path/to/test-data/inputs_1  # The directory that inputs are relative to. For users at
                                            # Diamond this should be set to '/'
...
    panddas_event_files:  # The paths to the inspect tables of the PanDDAs used to model the bound state.
    - processing/analysis/panddas/analyses/pandda_inspect_events.csv  # Again these are relative to 'dir'.
panddas_missing_ok: [ Mpro-x0089 ]  # List the dataset names that are in your model building directory that you want to export refined models for but that do not have corresponding PanDDA maps
```

### Missing MTZ File Errors

For `model_building` inputs every crystal must have an MTZ file. The collator reports an error, and will not
continue, if the `RefinementMTZ_latest` entry in SoakDB is empty or the file it names does not exist.

Fix the SoakDB entry or the file if you can. If the crystal really has no MTZ file then list it in
`mtz_missing_ok`, and it will be processed without one:

```yaml
# config.yaml
mtz_missing_ok:
  - Mpro-x0090
```

To list no crystals either leave the property out or use `mtz_missing_ok: []`. This does not apply to `manual`
inputs, where MTZ files remain optional.

### Multiple Reference Structures

You may have multiple reference datasets, for example because there are two major conformations that are present. This can be easily handled by adding multiple reference datasets in the config.

```yaml
# DO NOT USE TABS FOR THE WHITESPACE!
target_name: Mpro  # The name of your target. If you already have data on Fragalysis it should be the 'target' name that
                   # it appears under
base_dir: /some/path/to/test-data/inputs_1  # The directory that inputs are relative to. For users at
                                            # Diamond this should be set to '/'
ref_datasets:  # A set of exemplar datasets that you want aligned to every ligand binding site. If you have multiple
              # major classes of conformations there should be at least one of each class.
  - Mpro-IBM0045  # There are given with the dataset folder name/crystal id as it appears in the
                  # model_building directory
  - Mpro-x0089 # A second reference dataset which will be aligned to every site discovered
...
```

### Adding PDB structures to the alignment

If you have structures from the PDB or some other, non-PanDDA, source to add, this can be managed by creating a "manual" minput directory, which is structures like a model_building directory (dataset names for folders which contain structures), and adding it to the config.

```yaml
# DO NOT USE TABS FOR THE WHITESPACE!
target_name: Mpro  # The name of your target. If you already have data on Fragalysis it should be the 'target' name that
                   # it appears under
base_dir: /some/path/to/test-data/inputs_1  # The directory that inputs are relative to. For users at
                                            # Diamond this should be set to '/'
...
inputs:  # The datasources to collate
  - dir: dls/labxchem/data/2020/lb27995-1  # The target directory. This will pull data from
                                            # 'dir/processing/analysis/modeL_building'. This is relative to 'base_dir'.
    type: model_building  # This will always be model_building unless you have datasets from the pdb you want to align
                          # which is an advanced topic not covered here.
    code_prefix: m
    code_prefix_tooltip: Mpro structures
    soakdb: processing/database/soakDBDataFile.sqlite  # The path to the soakdb database relative to 'dir'.
    # Datasets that are not to be processed with XChemAlign can be added to a list to exclude
    exclude: [
      Mpro-IBM0057,
    ]
    panddas_event_files:  # The paths to the inspect tables of the PanDDAs used to model the bound state.
    - processing/analysis/panddas/analyses/pandda_inspect_events.csv  # Again these are relative to 'dir'.
  - dir: path/to/some/dir  # Folder containing directories which contain PDB structures (and possibly corresponding MTZs)
    type: manual
```

#### Ligand definition

The definition of what is considered to be a ligand is driven by the contents of the CIF file. For each crystal there
must be a single CIF file (referenced in SoakDB) and it must contain all the molecules that you want to be considered as
ligands. Typically there will be a single molecule, but it is possible (e.g. for combi-soaks) for there to be multiple
ones. An example can be found [here](content/CHIKV_MacB-x1739.cif). That CIF defines 3 ligands, named LIG, LG1 and LG2.
These must be defined in the `data_comp_list` block. Whatever is defined there is extracted out from its own
`data_comp_LG1` block (corresponding to the ligand name). The precise names of the ligand are not important, but it is
useful to follow a convention of using the name `LIG` if there is only one ligand, and using the names `LG1`, `LG2`, ...
if there are multiple ligands (the example file does not quite follow tht convention).

Those molecules are written to the metadata and are used to drive the XCA process. The metadata now looks like this:
```yaml
      ligand_cif:
        file: upload_1/crystallographic_files/CHIKV_MacB-x1739/CHIKV_MacB-x1739.cif
        sha256: d0556ef2b0c3bd065be7d29a3b37698bd1cb099a5122cb27f6fa6a75231a2a98
        source_file: data/lb32633-6/inputs/dls/labxchem/data/lb32633/lb32633-6/processing/analysis/model_building/CHIKV_MacB-x1739/merged.cif
        ligands:
          LG1: {smiles: 'Cc1cn[nH]c1-c1ccncc1'}
          LG2: {smiles: Nc1nnc2ccccn12}
          LIG: {smiles: O=C1NCCN1}
```
Note how multiple ligands can be present.

Another thing to consider here is the definition of those ligands in the PDB file. The same ligand names as are in the
CIF file must be used. Also, check the chain assignment of the ligands. Sometimes they are assigned to the wrong
chain.

When there are multiple ligands present the data for the `CompoundCode` and `CompoundSMILES` columns in soakDB must
correspond to those molecules.

For `CompoundCode` the codes must be semi-colon separated and must be in the same order as in the CIF file. So for the
above example the value would look like this: `code_for_lg1;code_for_lg2;code_for_lig`. If the number of values does
not match the number of molecules in the CIF file then an error is thrown.

For `CompoundSMILES` the same applies - semi-colon separated and the same order. But in the case that the soaked
compound is different to the modeled one the soaked one can also be specified according to the following:
`smiles1;smiles2 smiles3;smiles4`. In this case the second molecule (LG2) has a modeled SMILES of smiles2 and a
soaked SMILES of smiles3. Only use space to separate the modeled and soaked SMILES.

# Staging deployment

A separate version of XCA is deployed at `/dls/science/groups/i04-1/software/xchem-align-staging` for the testing new/experimental features. Depending on the status of the Fragalysis codebase, may also be required for upload to the staging version of Fragalysis. You should by default use the regular deployment, but if someone has told you to use the "staging" version of XCA these are the slightly modified commands from above:

## Only the very first time you use the staging environment:

```commandline
git config --global --add safe.directory /dls/science/groups/i04-1/software/xchem-align-staging
```

## Activate the environment

```commandline
source /dls/science/groups/i04-1/software/xchem-align-staging/act
conda activate /dls/science/groups/i04-1/software/xchem-align-staging/env_xchem_align
```

## Execution

Just as before:
```commandline
python -m xchemalign.collator -d <your working dir>
python -m xchemalign.aligner -d <your working dir>
tar cvfz <target_name>.tgz upload_1
```

# Non-Diamond instructions

1. **Set up** _(only once)_ your runtime environment _(easy)_
2. **Copy** relevant files from Diamond _(if not at Diamond)_

## 1. Setting up runtime environment _(only once)_

_You will need to install Python if you don't have it already. Conda/Miniconda are the easiest way to do this.
You will need to create a new environment with specifically python=3.10 or 3.11.

To run the XChemAlign tools you need to setup a Python environment.
This is described in more detail in the [Developer guide](DEV-GUIDE.md), but just to run the tools do this:

    python -m venv venv
    source venv/bin/activate
    pip install --upgrade pip
    pip install .

Make sure you use Python 3.10 or 3.11.
Those steps just install what you need to run the tools, not to develop them.
You only need to set up this environment once.

## 2. Copying files from Diamond _(if not at Diamond)_

This copies the necessary data from the Diamond file system to create an independent set of files that
can be worked with locally. The data for a single crystal is HUGE and it is not realistic to copy the
complete set of files, so `copier` just copies those that are required.

If you can run directly against the Diamond files system you do not need to use this tool.

This tool reads the SoakDB file (found at `processing/database/soakDBDataFile.sqlite`), reads the files that
are needed from the `mainTable` database table and copies those files to the output directory.
From there they can be tarred up and copied to your local system.

Copier can be run in 2 modes:
1. SSH to Diamond, and copy the files there, (`copy` mode), then tar of zip up those copied files and copy the archive
   to your working environment.
2. Use SCP to copy the files from Diamond directly your working environment (`scp` mode).

Both modes require you to have SSH login credentials t Diamond (e.g. a FedID account and a SSH key).
`scp` mode is simpler to run, but a lot slower.

The settings can be provided in a `config.yaml` file or as commandline arguments, or as a bit of both.
When running in `copy` mode using commandline arguments is probably easier, when running in `scp` mode using a config
file is probably easier.

A `config.yaml` file will look like this:

```yaml
target_name: Mpro

scp:
  server: ssh.diamond.ac.uk
  username: gse84885
  key: /home/username/.ssh/id_rsa
  base_dir: /

inputs:
- dir: dls/labxchem/data/2020/lb18145-153
  type: model_building
  code_prefix: m
  code_prefix_tooltip: Mpro structures
  soakdb: processing/database/soakDBDataFile.sqlite
  panddas_event_files:
    - processing/analysis/pandda_2_2020_04_25/analyses/pandda_inspect_events.csv
    - processing/analysis/pandda_2_2020_04_30/analyses/pandda_inspect_events.csv
    - processing/analysis/pandda_2_2020_05_10/analyses/pandda_inspect_events.csv
```

Some notes about this file:

1. The same file is used to configure the collator tool, which you will run after copying. As the outputs of `copier`
   are the inputs of `collator` some of the names can be confusing.
2. The `scp` section contains your SSH credentials that are used when using `scp` mode.
3. The default for `scp.server` is `ssh.diamond.ac.uk` so you do not actually need this setting.
4. If you don't specify a SSH key then all your SSH keys (in the ~/ssh directory) are loaded.
5. The default for `scp.base_dir` is `/` so you do not actually need this setting.
6. There can be multiple values for the contents of `inputs`. If so all are copied, unless the `--input-dir` option is
   specified, in which case just that one input is copied.
7. When copying multiple inputs some of the commandline options become ambiguous so can't be used.
8. When not using a config file, only a single input can be copied. Run multiple times to copy multiple visits.
9. Commandline options take preference over settings in the config file.

Usage:
```commandline
$ python -m xchemalign.copier --help
usage: copier.py [-h] [-c CONFIG_FILE] [-b BASE_DIR] [-i INPUT_DIR] [-s SOAKDB_FILE] [-p [PANDDAS_FILES ...]] -m {copy,scp} [--scp-username SCP_USERNAME] [--scp-server SCP_SERVER] [--scp-key SCP_KEY] -o OUTPUT_DIR
                 [-l LOG_FILE] [--log-level LOG_LEVEL]

copier

options:
  -h, --help            show this help message and exit
  -c CONFIG_FILE, --config-file CONFIG_FILE
                        Configuration file
  -b BASE_DIR, --base-dir BASE_DIR
                        Base directory. If running against the Diamond file system use /
  -i INPUT_DIR, --input-dir INPUT_DIR
                        Input directory (relative to base-dir) e.g. the dir with the data for your visit. e.g. dls/labxchem/data/2020/lb18145-153
  -s SOAKDB_FILE, --soakdb-file SOAKDB_FILE
                        Path to soakdb file relative to input-dir. Default is processing/database/soakDBDataFile.sqlite
  -p [PANDDAS_FILES ...], --panddas-files [PANDDAS_FILES ...]
                        Paths to CSV files with panddas data relative to input-dir
  -m {copy,scp}, --mode {copy,scp}
                        Mode of file copying
  --scp-username SCP_USERNAME
                        SCP username
  --scp-server SCP_SERVER
                        SCP server
  --scp-key SCP_KEY     SSH key
  -o OUTPUT_DIR, --output-dir OUTPUT_DIR
                        Output directory
  -l LOG_FILE, --log-file LOG_FILE
                        File to write logs to
  --log-level LOG_LEVEL
                        Logging level (0=INFO, 1=WARN, 2=ERROR)
```

Example using `scp` mode with only commandline options:
```commandline
$ python -m xchemalign.copier -b / -i dls/labxchem/data/2020/lb18145-153 \
  -p processing/analysis/pandda_2_2020_04_25/analyses/pandda_inspect_events.csv \
  processing/analysis/pandda_2_2020_04_30/analyses/pandda_inspect_events.csv \
  processing/analysis/pandda_2_2020_05_10/analyses/pandda_inspect_events.csv \
  -o xca-outputs -m scp --scp-user=username --scp-key ~/.ssh/id_rsa
```

That example copies the required data for the visit found at `/dls/labxchem/data/2020/lb18145-153` to the output directory
`xca-outputs`. The full paths of the files are retained, and typically the required files can be located
anywhere under the `processing` directory in unpredictable locations.
Only the SoakDB database knows where the necessary files are actually located.

The files copied are:
* the soakdb sqlite database file
* the PDB and MTZ files for each crystal
* the CIF file for the ligand in the crystal
* the panddas event map data in `pandda_inspect_events.csv` files
* the *best* panddas event map (`.ccp4` file) identified from the `.csv` file

Example using `scp` mode with config file options:
```commandline
$ python -m xchemalign.copier -c config.yaml -o xca-outputs -m scp
```

For using `copy` mode just change `--mode scp` to `--mode copy`.
The key difference is that `scp` mode is run remotely from your working environment whereas to use `copy` mode you must
first ssh to `ssh.diamond.ac.uk`, then run copier (having created a new working Python environment), then zip up the
copied files and copy them back to your working environment.
