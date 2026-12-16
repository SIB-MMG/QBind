# 3D-BioInfo - Protein-ligand interactions

The ligand-protein interactions constitute the third activity of the 3D-BioInfo community.  

This activity aims to create the conditions necessary for developing large-scale, high-quality, and
sustainable datasets of ligand-protein complexes. The project is divided into three pipelines: one for
data related to the complex, one for the protein data, and one for the ligand data.

Each pipeline is written in [Nextflow](https://www.nextflow.io/docs/latest/install.html). A
workflow system that allows the creation of processes individually, where each process does a
task. Each process can have its own coding language.

1. [Complex pipeline](#Complexes-pipeline)
2. [Protein pipeline](#Proteins-pipeline)
3. [Ligand pipeline](#Ligands-pipeline)
4. [Pipelines summary](#Summary)
5. [Docker](#Docker)
6. [Excluded molecules](#Excluded-molecules)

Pipelines are organized as follow:
![Pipelines organigram](./images/figure_1_pipelines-All.png)

## Complexes pipeline

![Complexes diagram](./images/figure_2_pipelines-complexes.png)

### How to run the pipeline

Run the pipeline in [Complexes](../Complexes/) by specifying the list file containing PDB ID (see [pdb_batch.list](./Examples/pdb_batch.list).)

<pre><code>nextflow run complexes_pipeline.nf --list {list_file}</code></pre>

Some parameters can be modified in the Complexes/nextflow.config

Check the example of [7a4z](./Examples/7a4z/).

### Processes

0. Cleanup rejected

   Clean structure folder if rejected before the end of the pipeline to avoid memory problem.

1. Download original coordinates

   The complex mmCIF file is downloaded from [PDBe](https://www.ebi.ac.uk/pdbe) (https://www.ebi.ac.uk/pdbe/entry-files/download). If not found the pipeline stops.
   The complex PDB file, if exists, is also downloaded from PDBe.

2. Analyse structure content

   The deposition date, the experimental method, the number of strands, the number of proteins, and the list of UniProt IDs are extracted from the mmCIF file.
   The pipeline stops is the number of proteins is too high.
   The experimental method must be x-ray diffraction.

3. Identify ligands and bound molecules

   Bound molecules are retrieved using the [PDBe API](https://www.ebi.ac.uk/pdbe/graph-api/pdbe_doc/) (https://www.ebi.ac.uk/pdbe/graph-api/pdb/bound_molecules/).
   A check is done on the mmCIF to see if bound molecules were not retrieve with the api (biological assembly).
   Molecules are kept as ligands if not in the ```excluded-molecules.list```. The process also checks if there are potential covalent links, and get the CCD code, the chain, and the residue number of the molecule.

4. First quality check

   The number of ligands is checked.
   The validation report in mmCIF format is downloaded from [RCSB](https://ftp.ebi.ac.uk/pub/databases/pdb/validation_reports/).
   The resolution and Rfree and Rfactor values are extracted from the complex mmCIF file if the validation report does not exist.
   The ramachandran report and the validation report of each ligands are extracted from the validation report.
   The pipeline stops if no ligand was found, if the number of ligands is higher than the specified parameter or if the resolution, Rfree, and Rfactor are too high.

5. Create ligand file

	If the complex PDB file exists, create a PDB file for each ligand from the PDB complex file.
	Downloads the mmCIF file for each ligand from [PDBeChem](https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd).
	The pipeline stops if the ligand mmCIF file cannot be found.

6. Identify reaction

	Send potiental covalent links to the ```identify_reaction.prl``` script to identify covalent reactions.
	Iterates over the ligand atoms to determine the reaction doing the covalent link.

7. Ligand quality check

	Check if ligands are missing atoms or have a low occupancy.
	The pipeline stops if missing atoms are found (check if the ligand is doing a covalent reaction before dicarding it) or if the occupancy is too low.

8. Second quality check

	Run gemmi to calculate crystal contacts within 4.5 Å and print all the pairs of atoms.
	The pipeline stops if crystal contacts are found near the ligand.

9. Calculate EDIA

   [!WARNING] Works with slurm.
	Retrieves the density map files from [PDB](https://ftp.ebi.ac.uk/pub/databases/pdb/validation_reports/).
	Converts the map files with gemmi.
	Calculate the EDIA of the complex using [density-fitness](https://github.com/PDB-REDO/density-fitness).

10. Third quality check

	Looking at the EDIA values, checks the resolution of the ligand, and of protein residues at 5Å and 7.5Å of the ligand.
	The pipeline stops if the resolution is less than 0.4 for at least one residue at 5Å or the ligand itself, or if at least one residue at 7.5Å has a resolution less than 0.2.

11. Get mutations and ptm

	Retrieves the mutated residues using the PDBe API (https://www.ebi.ac.uk/pdbe/graph-api/pdb/mutated_AA_or_NA/). For each mutations, gets the chain, the residue number, and the details of the mutation.
	Retrieves the post translational modifications using the PDBe API (https://www.ebi.ac.uk/pdbe/graph-api/pdb/modified_AA_or_NA/). For each post translational modification, gets the chain, the residue number, and the modified residue.

12. Get the binding affinity

	Grep the activity of the structure in bioactivity_report_full.tsv downloaded from [PDBeChem](https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/additional_data/bioactivity_reports).

13. Retrieve PROTOSS files

	Downloads tautomers and protonation states of the protein, in PDB file format, and the ligand, in SDF file format, through [ProToss](https://proteins.plus/api/protoss_rest).

14. Run SIENA

   For each ligand, find related binding sites ensembles using the [Proteins Plus API](https://proteins.plus/help/siena_rest).

15. Run PoseEdit

   For each ligand, get the protein-ligand interaction diagram retrieve from PoseEdit using the [Proteins Plus API](https://proteins.plus/help/poseview2_rest).

16. Retrieve PDB-redo files
   
	Downloads the PDB and mmCIF files from [PDB-REDO](https://pdb-redo.eu/db/).

17. Ligand poses similarity

   If more than one copy of a ligand is found, compute the similarity between poses by comparing close residues.

18. Get missing residues

   Get missing residue from the mmCIF and check if they could be close to the ligand by looking at the close residues list.

19. Calculate PLIP interactions

   Runs (PLIP)[https://plip-tool.biotec.tu-dresden.de/plip-web/plip/index] on the ProToss-protonated complex, to get protein-ligand interactions.

20. Report log

   Write the report for the current PDB ID and remove empty files.

### Filters

In the complexes pipeline, complexes have to pass some filters to create good benchmark sets. See the table below, to know in which processes complexes go through filters.

| Process                              | Filter                                                         |
|--------------------------------------|----------------------------------------------------------------|
| Download original coordinates        | Available mmCIF file                                           |
| Analyse structure content            | Number of protein(s) and strand(s), date                       |
| First quality check                  | Number of ligands, quality values, available validation report |
| Create ligand file                   | Available ligand mmCIF file                                    |
| Ligand quality check                 | Missing atoms                                                  |
| Second quality check                 | Presence of crystal contacts at 4.5Å                           |
| Calculate EDIA                       | Available density map file                                     |
| Third quality check                  | EDIA values                                                    |

### Statistics

Statistics were done using 203555 complexes. Parameters of the pipeline were maximum 4 proteins, 4 strands, 2 ligands, a maximum resolution of 2.5, and a maximum RFree value of 0.25 and R of 0.2 (with maximum difference between the two of 0.05). The execution time of the pipeline depends on the quality of the complexes, and on the html requests.

![Complexes filters](./images/figure_5_sankey.svg)

### Files

Resulting files of good structures are stored in data/complexes followed by the two middle letters of the PDB ID and the PDB ID. Each folder contains the following files.

| Filename                      | Content                                                   |
|-------------------------------|-----------------------------------------------------------|
| pdbid_bioactivity.tsv         | Bioactivity information from bioactivity_report_full.tsv* |
| pdbid_bound_molecules.csv     | Bound molecules, their chain and residue number           |
| pdbid_close_residues.csv      | List of residues close to each ligand at 5Å and 7.5Å      |
| pdbid_covalent_reaction.dat   | Covalent reaction with protein and ligand sites*          |
| pdbid_density_fitness.dat     | EDIA values calculated by density_fitness                 |
| pdbid_edia.log                | EDIA values for each ligand and their close residues      |
| pdbid_ligand_PROTOSS.sdf      | Ligand Protoss sdf file*                                  |
| pdbid_ligands_similarity.csv  | Similarity between ligand poses**                         |
| pdbid_log_PROTOSS.txt         | Log file from Protoss*                                    |
| pdbid_mutations.csv           | Mutations information*                                    |
| pdbid_pdb-redo.cif            | Structure cif file from PDB REDO*                         |
| pdbid_pdb-redo.pdb            | Structure pdb file from PDB REDO*                         |
| pdbid_plip_interactions.csv   | Protein-ligand interactions list                          |
| pdbid_POSEEDIT_ligand.svg     | Protein-ligand interactions image                         |
| pdbid_SIENA_ligand.csv        | Identity with similar binding sites                       |
| pdbid_ptm.csv                 | Post-translational modifications information*             |
| pdbid_ptm.csv                 | Post-translational modifications information*             |
| pdbid_structure.cif           | Structure mmCIF file                                      |
| pdbid_structure.pdb           | Structure pdb file*                                       |
| pdbid_uniprotID.list          | List of UniProt IDs*                                      |
| pdbid_validation.cif          | Structure validation cif file*                            |
| pdbid.log                     | Pipeline log file                                         |
| ccdid_chain_residuenumber.pdb | Ligand pdb file*                                          |
| ccdid.cif                     | Ligand cif file                                           |
*if exists; **if more than one copy

## Proteins pipeline

![Proteins diagram](./images/figure_3_pipelines-proteins.png)

### How to run the pipeline

Run the pipeline in [Proteins](../Proteins) by specifying the file list containing UniProt ID (see [up_batch.list](./Examples/up_batch.list)).

<pre><code>nextflow run proteins_pipeline.nf --list {file_list}</code></pre>

Check the example of [Q13627](./Examples/Q13627/).

### Processes

1. Get basic information

   Using the UniProt API (https://rest.uniprot.org/uniprotkb/) gets, the UniProtKB ID, the organism scientific name, the protein description, genes involved, and comments on the protein. Stops if UniProtKB is not available or is not working with the given UniProt ID.

2. Get list of PDB complexes

   Using the [PDBe API](https://www.ebi.ac.uk/pdbe/graph-api/pdbe_doc/), gets the list of PDB structures mapping to a UniProt accession sorted by coverage of the protein and, if the coverage is the same, gets the resolution.
   Gets also the ligands binding residues for a UniProt accession

3. Calculate PSS

   Gets the list of PDB structures with the correct chain of the protein from PDBe API to create the structure list needed by [PSS](http://thomasgaillard.fr/pss/#presentation).
   Downloads the PDB files from PDBe (https://www.ebi.ac.uk/pdbe/entry-files/download/).
   Then perform PSS using the structure list, and write an html report.

4. Get the activity

   Get the ChEMBL ID of the protein from the [ChEMBL API](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services) (https://www.ebi.ac.uk/chembl/api/data/target). Get the activity for each ChEMBL ID using the API.
   Keep only binding assays with nM as standard unit, '=' for the standard relation, positive standard values, and no data validity comment or manually validated. Standard type must be IC50, Ki, or Kd.
   Best values are kept for each molecule. Molecules are considered as actives if their [pChEMBL](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions#what-is-pchembl) value is higher than 6 (< 1 µM), otherwise they are considered as inactives.

   To compute a list of alleged inactives, fingerprints of actives and inactives are retrieved from the [chembl_35.fps.gz](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/) file. Then, we iterate through the randomized lines of the file and get ChEMBL ID of molecules that have a similarity of at least 0.7 with at least one inactive an less than 0.3 with actives using the Tanimoto similarity in [RDKit](https://github.com/rdkit/rdkit).

5. Get the binding sites

   Get all the binding sites in [BioLip 2](https://zhanggroup.org/BioLiP/) for the current UniProt ID.

6. Run DoGSite3

   Picks the complex with the highest coverage from uniprotid_complexes.tsv and runs [DoGSite3](https://proteins.plus/help/dogsite3_rest).

7. Report log

   Write the report for the current UniProt ID.

### Files

Resulting files for proteins are stored in data/proteins followed by the first letter of the UniProt ID and the UniProt ID. Each folder contains the following files.

| Filename                    | Content                                                    |
|-----------------------------|------------------------------------------------------------|
| pss (folder)                | PSS results*                                               |
| uniprotid_activity.csv      | List of actives, inactives and alleged inactives           |
| uniprotid_binding_sites.csv | List of residues and their presence for each binding site* |
| uniprotid_complexes.tsv     | List of PDB structures containing the protein*             |
| uniprotid_dogsite3.tsv      | DoGSite3 results*                                          |
| uniprotid_uniprot_data.dat  | Information from UniProtKB*                                |
| uniprotid.log               | Pipeline log file                                          |
*if exists

## Ligands pipeline

![Ligands diagram](./images/figure_4_pipelines-ligands.png)

### How to run the pipeline

Run the pipeline in [Ligands](../Ligands/) by specifying the file list containing CCD ID (see [ccd_batch.list](./Examples/ccd_batch.list)).

<pre><code>nextflow run ligands_pipeline.nf --list {file_list}</code></pre>

Check the example of [6SD](./Examples/6SD/).

### Processes

1. Download original coordinates

   Downloads the mmCIF and SDF files from [PDBeChem](http://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd/).
   The pipeline stops if the files cannot be downloaded.

2. Druglikeness check

   Reads the mmCIF file and finds the molecular weight, the number of rotatable bonds, heavy atoms, H acceptors, H donors, rings, aromatic rings, the ClogP, ...
   Checks Lipinski, Ghose, Veber, Muegge, and the Rule of Three.
   Gets the ligand ID in other databases (PDB, ChEMBL, PubChem, Drugbank, ChEBI, Drugcentral, ZINC).

3. Get partial charges

   Calculates the partial atomic charges using [ChargeFW2](https://github.com/sb-ncbr/ChargeFW2/tree/master).

4. Get conformers

   Gets the protonation state at physiological pH using [Dimorphite DL](https://github.com/durrantlab/dimorphite_dl), then creates possible 3D conformers using [RDKit](https://github.com/rdkit/rdkit) and stores them in an SDF file.

5. Get list of complexes

   Using the [PDBe API](https://www.ebi.ac.uk/pdbe/graph-api/pdbe_doc/), gets the list of PDB complexes in which the ligand is found.

6. Report log

   Write the report for the current CCD ID.

### Files

Resulting files for ligands are stored in data/ligands followed by the first letter of the CCD ID and the CCD ID. Each folder contains the following files.

| Filename             | Content                                      |
|----------------------|----------------------------------------------|
| charges (folder)     | Atomic Charge Calculator II results*         |
| ccdid_conformers.sdf | 3D conformers at physiological pH*           |
| ccdid_ligandIDs.list | Ligand IDs in other databases*               |
| ccdid_pdbechem.dat   | Information on the ligand                    |
| ccdid_pdbIDs.list    | List of PDB structures containing the ligand |
| ccdid.cif            | Ligand cif file                              |
| ccdid.log            | Pipeline log file                            |
| ccdid.pdb            | Ligand pdb file*                             |
*if exists

## Summary

### Complexes pipeline

| Processes                     | Language  | Software used                                 | Input                                                  | Output                                   |
|-------------------------------|-----------|-----------------------------------------------|--------------------------------------------------------|------------------------------------------|
| Cleanup rejected              | Bash      |                                               | PDB ID                                                 | 
| Download original coordinates | Bash      | PDBe database                                 | PDB ID                                                 | Complex PDB and mmCIF files              |
| Analyse structure content     | Python3   |                                               | Complex mmCIF file                                     | UniProt IDs list                         |
| Identify ligands              | Python3   | PDBe API                                      | Complex mmCIF file                                     | Bound molecules list, potential cov. link|
| First quality check           | Python3   | PDB database                                  | Complex mmCIF file, bound molecules list               | Validation report mmCIF file             |
| Create ligands files          | Bash      | PDBeChem database                             | Complex PDB file, bound molecules list                 | Ligands PDB and CIF files                |
| Identify covalent reaction    | Bash/Perl | Docker (identify_reaction.prl)                | Complex and ligands CIF files, potential cov. link     | Covalent reaction data                   |
| Ligand quality check          | Python3   |                                               | Complex and ligands files, covalent link               |                                          |
| Second quality check          | Python3   | Docker (gemmi)                                | Complex mmCIF file, bound molecules list               |                                          |
| Calculate EDIA                | Bash      | RCSB database, Docker(gemmi, density-fitness) | Complex mmCIF file                                     | Density fitness data                     |
| Third quality check           | Python3   |                                               | Density fitness data, complex mmCIF file, ligands list | Close residues                           |
| Get mutations and PTMs        | Python3   | PDBe API                                      | Close residues                                         | Mutations and PTMs data                  |
| Get binding affinity          | Python3   | PDBeChem bioactivity report                   | UniProt IDs list, ligand mmCIF file                    | Binding affinity data                    |
| Retrieve ProToss files        | Python3   | Proteins Plus API                             | PDB ID                                                 | ProToss protein PDB, and ligand SDF files|
| Run SIENA                     | Python3   | Proteins Plus API                             | PDB ID, bound molecules list                           | SIENA results in csv                     |
| Run PoseEdit                  | Python3   | Proteins Plus API                             | PDB ID, bound molecules list                           | PoseEdit results in svg                  |
| Retrieve PDB-REDO files       | Bash      | PDB-REDO database                             | PDB ID                                                 | PDB-REDO PDB and mmCIF files             |
| Ligand poses similarity       | Python3   |                                               | Close residues, ligands list                           | Poses similarity                         |
| Get missing residues          | Python3   |                                               | Close residues, complex mmCIF file                     |                                          |
| Calculate PLIP interactions   | Python3   | PLIP                                          | ProToss files, bound molecules list                    | Protein-ligand interactions              |
| Report log                    | Bash      |                                               | Logs from all processes                                | Log                                      |


### Proteins pipeline

| Processes             | Language | Software used                      | Input                   | Output                |
|-----------------------|----------|------------------------------------|-------------------------|-----------------------|
| Get basic information | Python3  | UniProt KB                         | UniProt ID              | UniProt data          |
| Get list of complexes | Python3  | PDBe API                           | UniProt ID              | List of PDB complexes |
| Calculate PSS         | Python3  | PDBe API, Docker (PSS)             | UniProt ID              | PSS html report       |
| Get activity          | Python3  | ChEMBL API, Docker (activity data) | UniProt ID              | Activity data         |
| Get binding sites     | Python3  | Docker (BioLip)                    | UniProt ID              | Binding sites         |
| Run DoGSite3          | Python3  | Proteins Plus API                  | List of PDB complexes   | Pocket properties     |
| Report log            | Bash     |                                    | Logs from all processes | Log                   |

### Ligands pipeline

| Processes             | Language | Software used     | Input                   | Output                      |
|-----------------------|----------|-------------------|-------------------------|-----------------------------|
| Download coordinates  | Python3  | PDBeChem database | CCD ID                  | mmCIF and SDF files         |
| Druglikeness check    | Python3  |                   | mmCIF file              | PDBeChem data, UniChem list |
| Partial charges       | Bash     | Docker (ACC II)   | SDF file                | Partial charges             |
| Get conformers        | Python3  | Dimorphite, RDKit | PDBeChem data           | 3D conformers               |
| Get list of complexes | Bash     | PDBe API          | CCD ID                  | List of PDB complexes       |
| Report log            | Bash     |                   | Logs from all processes | Log                         |

# Docker

Everything that is needed in the pipelines is available via a unique docker. The base image of the docker is Ubuntu 24.04. The docker can be stored with the GitHub repository. The environment is Debian non-interactive. Python3 is installed with different basic commands. density_fitness, needed to calculate EDIA, is installed from https://github.com/PDB-REDO/density-fitness.git. Gemmi, which is used to calculate crystal contacts and convert density maps, is installed from https://github.com/project-gemmi/gemmi.git. Algorithm Cluster is installed from https://cpan.metacpan.org/authors/id/M/MD/MDEHOON for the use of PSS. PSS, which is needed to calculate the protein flexibility, is installed from http://thomasgaillard.fr/pss. ChargeFW2, used to generate ligands partial charges, is installed from https://github.com/sb-ncbr/ChargeFW2.git. 
The Chemical Components Dictionary is downloaded as a cif format from https://files.wwpdb.org/pub/pdb/data/monomers/components.cif. The full report of bioactivity used in the complexes pipeline is downloaded from https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/additional_data/bioactivity_reports/. 
Other files already calculated or generated are included:
-	excluded_molecules.list: the list of excluded small molecules
-	identify_reaction.prl: Perl script to determine which covalent reaction occurs between a ligand and a protein
-	BioLip.txt.gz: Downloaded from https://zhanggroup.org/BioLiP/, contains binding residues for PDB entries
-	chembl_35_descriptors.csv: Fingerprints calculate for small molecules from ChEMBL 35
-	chembl_35_bioactives_homosapiens.csv: Bioactivity downloaded for homo sapiens from ChEMBL 35
-	components_oiister.csv: OiiSTER calculated for every small molecule in the Chemical Component Dictionary
The use of the docker image is defined in the nextflow.config file for each pipeline and the image is used automatically.

# Excluded molecules

The list of excluded molecules is constructed as from the Chemical Components Dictionary:
-	_chem_comp.pdbx_type is not HETIC, HETAI, HETAS, HETAC, ATOMS, ATOMP, ATOMN, or ? (http://mmcif.rcsb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_struct_asym.pdbx_type.html) 
-	The molecule contains at least one carbon
-	The molecule contains at least 8 heavy atoms
-	_chem_comp.type is not non-polymer
