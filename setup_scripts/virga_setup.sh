mkdir -p ./reference_files/blast_db
mkdir -p ./reference_files/foldseek_db
mkdir -p ./reference_files/colabfold_db

ln -s /data/bioref/blast/uniprot/* ./reference_files/blast_db
ln -s /datasets/work/ev-aiml-in-gems/reference/shared/bio_databases/Bioinformatic_Tools_Databases/foldseek/afdb_swissprot/* ./reference_files/foldseek_db
ln -s /data/bioref/colabfold/* ./reference_files/colabfold_db

mkdir -p ./tools/deepgose
mkdir -p ./tools/protrek

ln -s /datasets/work/aebfsp-ddmoleculardesign/reference/Helen_Power/tools/deepgo2/data tools/deepgose
ln -s /datasets/work/aebfsp-protein-design-tools/work/tools/ProTrek tools
ln -s /datasets/work/aebfsp-protein-design-tools/work/tools/proteinfer tools

# Gene Ontology Reference files
wget -P reference_files https://purl.obolibrary.org/obo/go/go-basic.obo
## GOslim subsets for categorising annotations ##
## See ttps://geneontology.org/docs/go-subset-guide/ for more options
# generic
wget -P reference_files https://current.geneontology.org/ontology/subsets/goslim_generic.obo
# prokaryote
wget -P reference_files https://current.geneontology.org/ontology/subsets/goslim_prokaryote.obo
