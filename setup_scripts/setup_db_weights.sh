#!/bin/bash

######################################################################
#### Script to download required database files and model weights ####
######################################################################

#############################################################
#### GO, EC, Rhea and SwissProt reference file downloads ####
#############################################################

## GO, EC and Rhea to SwissProt mappings ##
# Swiss-Prot database file for mapping GO / EC numbers to BLAST and FoldSeek hits 
wget -P reference_files https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz
gzip -d reference_files/uniprot_sprot.dat.gz
# Enzyme Commission database file
wget -P reference_files https://ftp.expasy.org/databases/enzyme/enzyme.dat
# Rhea to Swiss-Prot mapping
wget -P reference_files https://ftp.expasy.org/databases/rhea/tsv/rhea2uniprot%5Fsprot.tsv

## GO, EC and Rhea mappings to each other and obsolete terms ##
wget -P reference_files https://purl.obolibrary.org/obo/go/go-basic.obo
wget -P reference_files https://geneontology.org/external2go/ec2go
wget -P reference_files https://geneontology.org/external2go/rhea2go
wget -P reference_files https://ftp.expasy.org/databases/enzyme/enzclass.txt 
wget -P reference_files https://ftp.expasy.org/databases/rhea/txt/rhea-reactions.txt.gz
gzip -d reference_files/rhea-reactions.txt.gz
wget -P reference_files https://ftp.expasy.org/databases/rhea/tsv/rhea2ec.tsv 

## GOslim subsets for categorising annotations ##
## See ttps://geneontology.org/docs/go-subset-guide/ for more options
# generic
wget -P reference_files https://current.geneontology.org/ontology/subsets/goslim_generic.obo
# prokaryote
wget -P reference_files https://current.geneontology.org/ontology/subsets/goslim_prokaryote.obo

## Generate mapping files
python reference_files/mapping_scripts/generate_GO_EC_Rhea_maps.py
python reference_files/mapping_scripts/generate_sprot_annotation_maps.py \
    -u reference_files/uniprot_sprot.dat -e reference_files/enzyme.dat \
    -r reference_files/rhea2uniprot_sprot.tsv -o reference_files

#######################################################
#### Blast, Foldseek, Colabfold Database Downloads ####
#######################################################

# Blast DB
mkdir -p reference_files/blast_db
wget -P reference_files/blast_db https://ftp.ncbi.nlm.nih.gov/blast/db/swissprot.tar.gz
tar xvzf reference_files/blast_db/swissprot.tar.gz
# Foldseek DB
mkdir -p reference_files/foldseek_db
wget -P reference_files/foldseek_db https://foldseek.steineggerlab.workers.dev/afdb_swissprot.tar.gz
tar xvzf reference_files/foldseek_db/afdb_swissprot.tar.gz
# Colabfold DB
mkdir -p reference_files/colabfold_db
wget -P reference_files/colabfold_db https://wwwuser.gwdg.de/~compbiol/colabfold/colabfold_envdb_202108.tar.gz
tar xvzf reference_files/colabfold_db/colabfold_envdb_202108.tar.gz

###################################
####       Model weights       ####
###################################

# DeepGO-SE
mkdir -p model_weights/deepgose
wget -P model_weights/deepgose https://deepgo.cbrc.kaust.edu.sa/data/deepgo2/data.tar.gz
tar xvzf model_weights/deepgose/data.tar.gz
# ProTrek
chmod +x ./setup_scripts/protrek_downloads.sh
./setup_scripts/protrek_downloads.sh