'''
Script for generating dictionaries of GO and EC terms. 
GO and EC dictionaries also map to Rhea IDs. 
'''

from collections import defaultdict
import re
import json
import os

# Define file paths
go_obo_path = 'reference_files/go-basic.obo'
ec2go_path = 'reference_files/ec2go'
rhea2go_path = 'reference_files/rhea2go'
enzyme_dat_path = 'reference_files/enzyme.dat'
enzclass_path = 'reference_files/enzclass.txt'
rhea_reactions_path = 'reference_files/rhea-reactions.txt'
rhea2ec_path = 'reference_files/rhea2ec.tsv'

def parse_go_obo(file_path):
    go_dict = {}
    
    with open(file_path, 'r') as file:
        # Read go-basic.obo file and split at each new line
        chunks = file.read().split('\n\n')
    
    for chunk in chunks:
        # Remove leading/trailing whitespace and split chunk into lines
        lines = chunk.strip().split('\n')
        
        # Initialize a dictionary to hold data for the current term
        term_data = {}
        
        for line in lines:
            line = line.strip()
            
            # Check if the chunk represents a GO term
            if line == "[Term]":
                term_data = {}  # Reset term_data for a new term
            elif line.startswith("id: GO:"):
                term_data['id'] = line.split(" ")[1]
            elif line.startswith("name: "):
                term_data['name'] = line[6:]
            elif line.startswith("namespace: "):
                term_data['namespace'] = line.split(" ")[1]
            elif line.startswith("def: "):
                definition = line.split('"')[1]  # Extract definition inside quotes
                term_data['def'] = definition
            elif line.startswith("is_a: "):
                is_a_id = line.split(" ")[1]
                if 'is_a' not in term_data:
                    term_data['is_a'] = []
                term_data['is_a'].append(is_a_id)
            elif line.startswith("replaced_by: ") or line.startswith("consider: "):
                replacement_id = line.split(" ")[1]
                if 'replacement_ids' not in term_data:
                    term_data['replacement_ids'] = []
                term_data['replacement_ids'].append(replacement_id)
        
        # If term_data is populated and has an ID, add ID and info to go_dict
        if term_data and 'id' in term_data:
            go_dict[term_data['id']] = [
                term_data.get('name', ''),  # GO Name
                term_data.get('namespace', ''),
                term_data.get('def', ''),
                [],  # Placeholder for EC number(s)
                [],  # Placeholder for EC number description(s)
                [],  # Placeholder for Rhea ID(s)
                [],  # Placeholder for Rhea description(s)
                term_data.get('is_a', []),  # Collecting 'is_a' (parent) GO IDs
                term_data.get('replacement_ids', []) #adding replacement ids for obsolete go terms
            ]

    # Remove uninformative GO IDs including depth 00 IDs and their alt_ids
    #(GO:0005575 = cellular component, GO:0008150 = biological process, GO:0003674 = molecular function)
    uninformative_ids = [
        'GO:0005575', 'GO:0008150', 'GO:0003674', 'GO:0000004', 'GO:0007582', 
        'GO:0044699', 'GO:0008372', 'GO:0005554', 'GO:0044464', 'GO:0009987',
        'GO:0008151', 'GO:0044763', 'GO:0050875', 'GO:0000267'
    ]
    for go_id in uninformative_ids:
        go_dict.pop(go_id, None)

    return go_dict
    
# Function to parse the ec2go file
def parse_ec2go(file_path):
    ec2go_dict = defaultdict(list)
    go2ec_dict = defaultdict(list)
    with open(file_path, 'r') as file:
        for line in file:
            if line.strip() and not line.startswith("!"):
                parts = line.strip().split(' ')
                ec = parts[0].replace("EC:", "")  # EC number without "EC:" prefix
                go_id = parts[-1]
                ec2go_dict[ec].append(go_id)
                go2ec_dict[go_id].append(ec)
    return ec2go_dict, go2ec_dict

# Function to parse the rhea2go file
def parse_rhea2go(file_path):
    go2rhea_dict = defaultdict(list)
    with open(file_path, 'r') as file:
        for line in file:
            if line.strip() and not line.startswith("!"):
                parts = line.strip().split(' ')
                rhea = parts[0].replace("RHEA:", "")  # Rhea ID
                go_id = parts[-1]
                go2rhea_dict[go_id].append(rhea)
    return go2rhea_dict

#Parse the enzyme.dat file
def parse_enzyme_dat(file_path):
    ec_dict = {}
    ec_dict['0.0.0.0'] = ['not an enzyme', []]
    with open(file_path, 'r') as file:
        ec_id = None
        description = []
        for line in file:
            line = line.strip()
            if line.startswith("ID"):
                if ec_id and description:
                    ec_dict[ec_id] = [" ".join(description).strip(), []]
                ec_id = line.split()[1]  # Capture EC number (without "EC:" prefix)
                description = []  # Reset description list
            elif line.startswith("DE") and ec_id:
                description.append(line[3:].strip())  # Collect description lines
        # Ensure the last entry is added
        if ec_id and description:
            ec_dict[ec_id] = [" ".join(description).strip(), []]
    return ec_dict

# Function to parse the enzclass.txt file and correctly build descriptions for partial EC numbers
def parse_enzclass(file_path, ec_dict=None):
    if ec_dict is None:
        ec_dict = {}

    with open(file_path, 'r') as file:
        # Dictionaries to store descriptions at each level
        level_1_desc = {}
        level_2_desc = {}
        level_3_desc = {}

        for line in file:
            line = line.strip()
            
            # Match EC numbers formatted as digits, periods, and hyphens
            match = re.match(r"(\d\.[\d\s-]+\.[\d\s-]+\.-)", line)
            if match:
                ec_number_with_spaces = match.group(1)
                ec_number = ec_number_with_spaces.replace(" ", "")
                description = line[len(ec_number_with_spaces):].strip()

                # Determine the EC number level
                parts = ec_number.split('.')
                
                # Top-level EC number (e.g., 1.-.-.-)
                if len(parts) == 4 and parts[1] == '-' and parts[2] == '-' and parts[3] == '-':
                    level_1_desc[ec_number] = description
                    ec_dict[ec_number] = [description, []]
                
                # Second-level EC number (e.g., 1.1.-.-)
                elif len(parts) == 4 and parts[2] == '-' and parts[3] == '-':
                    parent_ec = f"{parts[0]}.{'-.-.-'}"
                    full_description = level_1_desc.get(parent_ec, '') + " " + description
                    level_2_desc[ec_number] = full_description.strip()
                    ec_dict[ec_number] = [full_description.strip(), []]
                
                # Third-level EC number (e.g., 1.1.1.-)
                elif len(parts) == 4 and parts[3] == '-':
                    parent_ec_2 = f"{parts[0]}.{parts[1]}.{'-.-'}"
                    full_description = level_2_desc.get(parent_ec_2, '') + " " + description
                    ec_dict[ec_number] = [full_description.strip(), []]

    return ec_dict

#Integrate both enzclass and enzyme.dat terms
def integrate_ec_dicts(enzyme_dat_path, enzclass_path):
    # Parse the enzyme.dat file to get initial ec_dict
    ec_dict = parse_enzyme_dat(enzyme_dat_path)
    
    # Parse the enzclass.txt file and integrate it into ec_dict
    ec_dict = parse_enzclass(enzclass_path, ec_dict)
    
    return ec_dict


# Function to parse rhea-reactions.txt file and extract definitions
def parse_rhea_reactions(file_path):
    rhea_definition_dict = {}
    with open(file_path, 'r') as file:
        entry = None
        for line in file:
            line = line.strip()
            if line.startswith("ENTRY"):
                entry = line.split()[1]
            elif line.startswith("DEFINITION") and entry:
                definition = line.split("  ", 1)[1]
                rhea_definition_dict[entry] = definition
            elif line.startswith("///"):
                entry = None
    return rhea_definition_dict

def parse_rhea2ec(file_path):
    ec2rhea_dict = defaultdict(list)
    with open(file_path, 'r') as file:
        for line in file:
            if line.strip() and not line.startswith("RHEA_ID"):  # Skip header line
                parts = line.strip().split('\t')
                rhea_id = parts[0]
                ec_id = parts[3]  # EC number is in the last column (index 3)
                ec2rhea_dict[ec_id].append(rhea_id)
    return ec2rhea_dict

# Parsing the files
go_dict = parse_go_obo(go_obo_path)
ec2go_dict, go2ec_dict = parse_ec2go(ec2go_path)
go2rhea_dict = parse_rhea2go(rhea2go_path)
ec_dict = integrate_ec_dicts(enzyme_dat_path, enzclass_path)
rhea_definition_dict = parse_rhea_reactions(rhea_reactions_path)
ec2rhea_dict = parse_rhea2ec(rhea2ec_path)

# Re-integrating EC and Rhea definitions into the GO dictionary
for go_id, info in go_dict.items():
    ec_numbers = go2ec_dict.get(go_id, [])
    rhea_ids = go2rhea_dict.get(go_id, [])

    # Add EC numbers and their descriptions
    if len(ec_numbers) == 1:
        info[3] = ec_numbers[0]
        #extract ec definition from ec_dict
        info[4] = ec_dict.get(ec_numbers[0])[0]
    if len(ec_numbers) > 1:
        if any('-' in ec for ec in ec_numbers) == False:
            info[3] = [ec for ec in ec_numbers]
            info[4] = [ec_dict.get(ec)[0] for ec in ec_numbers]
        #if ec numbers list contains a partial EC number, only append the partial number
        #to avoid long lists of level 4 ec numbers
        elif any('-' in ec for ec in ec_numbers) == True:
            info[3] = ec_numbers[0]
            info[4] = ec_dict.get(ec_numbers[0])[0]

    # Add Rhea IDs and their descriptions
    if rhea_ids:
        rhea_descriptions = [rhea_definition_dict.get(rhea, '') for rhea in rhea_ids]
        info[5] = "; ".join([rhea for rhea in rhea_ids]) if rhea_ids else ""
        info[6] = "; ".join(rhea_descriptions) if rhea_descriptions else ""

# Integrating Rhea IDs into ec_dict
for ec_id, rhea_ids in ec2rhea_dict.items():
    if ec_id in ec_dict:
        ec_dict[ec_id][1] = rhea_ids  # Add Rhea IDs to index 1

# Integrating GO information into ec_dict
for ec_id, go_ids in ec2go_dict.items():
    if ec_id in ec_dict:
        # Ensure ec_dict[ec_id] is a list with at least 6 elements
        if len(ec_dict[ec_id]) < 6:
            ec_dict[ec_id].extend([[], [], [], []])
        for go_id in go_ids:
            if go_id in go_dict:
                go_term, namespace, definition = go_dict[go_id][:3]
                ec_dict[ec_id][2].append(go_id)          # GO ID
                ec_dict[ec_id][3].append(go_term)        # GO Term
                ec_dict[ec_id][4].append(namespace)      # Namespace
                ec_dict[ec_id][5].append(definition)     # Definition

#Create dictionaries mapping obsolete go ids and transferred EC numbers to their replacements
##Note: some transferred entries map to an entry that has also been transferred
transferred_ecs = {}
for ec_id in ec_dict:
    if ec_dict[ec_id][0].startswith('Transferred entry'):
        #define pattern to match all ec numbers in description
        pattern = r'([\d\-]+\.[\d\-]+\.[\d\-]+\.[\d\-]+)'
        ec_numbers = re.findall(pattern, ec_dict[ec_id][0])
        new_ecs = []
        for ec_number in ec_numbers:
            #check if the new ec number has been transferred to another ec number
            if ec_dict[ec_number][0].startswith('Transferred entry'):
                double_transferred_ecs = re.findall(pattern, ec_dict[ec_number][0])
                for ec in double_transferred_ecs:
                    new_ecs.append(ec)
            else:
                new_ecs.append(ec_number)
        transferred_ecs[ec_id] = new_ecs

#does not collect obsolete ids with no alternate ids 
obsolete_gos = {}
for go_id in go_dict:
    if go_dict[go_id][0].startswith('obsolete'):
        if go_dict[go_id][8]:
            obsolete_gos[go_id] = go_dict[go_id][8]

#export go and ec dictionaries to json files
os.makedirs("reference_files", exist_ok=True)

with open('reference_files/go_dict.json', 'w') as json_file:
    json.dump(go_dict, json_file)

with open('reference_files/ec_dict.json', 'w') as json_file:
    json.dump(ec_dict, json_file)

with open('reference_files/obsolete_gos.json', 'w') as json_file:
    json.dump(obsolete_gos, json_file)

with open('reference_files/transferred_ecs.json', 'w') as json_file:
    json.dump(transferred_ecs, json_file)