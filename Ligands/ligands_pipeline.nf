#!/usr/bin/env nextflow

nextflow.enable.dsl=2

//--------------------------//
//         WORKFLOW         //
//--------------------------//

workflow {
    
    lig_ch = Channel
        .fromPath(params.list)
        .splitText()
        .map { it.trim().toUpperCase() }  
        .filter { it }

    // 1. download coordinates file
    download_coordinates(lig_ch)

    // 2. extract data from cif
    druglikeness_check(download_coordinates.out.cifFile)

    // 3. partial charges
    partial_charges(download_coordinates.out.sdfFile)

    // 4. get conformers
    get_conformers(druglikeness_check.out.pdbechemdat)
    
    // 5. get list of complexes
    get_list_of_complexes(lig_ch)

    log_ch = download_coordinates.out.log
        .join(druglikeness_check.out.log)
        .join(partial_charges.out.log)
        .join(get_conformers.out.log)
        .join(get_list_of_complexes.out.log)
        .map { lig_id, s1, s2, s3, s4, s5 ->
                def logs = [s1, s2, s3, s4, s5].findAll { it != null }
                tuple(lig_id, logs.join(''))
        }
    report_log(log_ch)
}

//--------------------------//
//        PROCESSES         //
//--------------------------//

// 1. download coordinates file
process download_coordinates {

    // In python3
    // Download mmCIF and SDF files from PDBeChem

    label 'withdocker'
    tag "${lig_id}"
    errorStrategy 'ignore'

    input:
        val(lig_id)
 
    output:
        tuple val(lig_id), path('*.cif'), emit: cifFile, optional: true
        tuple val(lig_id), path('*.sdf'), emit: sdfFile, optional: true
        tuple val(lig_id), stdout, emit: log


    script:
    """   
        #!/usr/bin/python3
        
        import os, time

        print("Downloading files\\n")
        ligandID="${lig_id}"
        
        first_char=ligandID[0]

        url = f"http://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd/{first_char}/{ligandID}/{ligandID}.cif" 
        returned_value = os.system(f"curl -s '{url}' > {ligandID}.cif")
        retrieved = True

        if (returned_value != 0):
            time.sleep(10)
            returned_value = os.system(f"curl -s '{url}' > {ligandID}.cif")
            if (returned_value != 0):
                retrieved=False
                print("\\nA problem occured while downloading the CIF file. Please check the validity of the Ligand ID or your internet access")
        
        if retrieved:
            with open(f"{ligandID}.cif", "r") as f:
                tmp = f.read().lower()

            if "not found" in tmp:
                print("    A problem occured, CIF file not found. Please check the validity of the ligand ID.")
            elif not tmp:
                print("    A problem occured, CIF file empty.")
            else:
                print("    CIF file found.")

                url = f"http://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd/{first_char}/{ligandID}/{ligandID}_model.sdf" 
                returned_value = os.system(f"curl -s '{url}' > {ligandID}.sdf")
                retrieved = True
            
                if (returned_value != 0):
                    time.sleep(10)
                    returned_value = os.system(f"curl -s '{url}' > {ligandID}.sdf")
                    if (returned_value != 0):
                        retrieved = False
                        print("    A problem occured while downloading the SDF file. Please check the validity of the Ligand ID or your internet access")
                    
                if retrieved:
                    with open(f"{ligandID}.sdf", "r") as f:
                        tmp = f.read().lower()

                    if "not found" in tmp:
                        print("    A problem occured, SDF file not found. Please check the validity of the ligand ID.")
                    elif not tmp:
                        print("    A problem occured, SDF file empty.")
                    else:
                        print("    SDF file found.")

        """
}        

// 2. extract data from cif
process druglikeness_check {

    // In Python3
    // Extract data from the mmCIF file
    // Check the druglikeness

    label 'withdocker'
    tag "${lig_id}"
    errorStrategy 'ignore'

    input:
        tuple val(lig_id), path(cifFile)
    
    output:
        tuple val(lig_id), path('*.dat'), emit: pdbechemdat
        path '*_ligandIDs.list', optional: true
        tuple val(lig_id), stdout, emit: log

    
    script:
    """
        #!/usr/bin/python3

        from pdbeccdutils.core import ccd_reader
        from pdbeccdutils.core.fragment_library import FragmentLibrary
        from rdkit import Chem
        from rdkit.Chem import QED
        from rdkit.Contrib.SA_Score import sascorer
        import pandas as pd
        import re

        lipinski_rules = {
            'exactmw': ['max', 500],
            'NumHBA': ['max', 10],
            'NumHBD': ['max', 5],
            'CrippenClogP': ['max', 5]
        }
        ghose_rules = {
            'exactmw': ['range', (180, 480)],
            'CrippenClogP': ['range', (-0.4, 5.6)],
            'CrippenMR': ['range', (40, 130)],
            'NumAtoms': ['range', (20, 70)]
        }
        veber_rules = {
            'tpsa': ['max', 140],
            'NumRotatableBonds': ['max', 10]
        }
        rule_of_three = {
            'exactmw': ['max', 300],
            'CrippenClogP': ['max', 3],
            'NumHBD': ['max', 3],
            'NumHBA': ['max', 3],
            'NumRotatableBonds': ['max', 3]
        }
        muegge_rules = {
            'exactmw': ['range', (200, 600)],
            'CrippenClogP': ['range', (-2, 5)],
            'NumRings': ['max', 7],
            'NumC': ['min', 4],
            'NumHeteroatoms': ['min', 1],
            'NumHBD': ['max', 5],
            'NumHBA': ['max', 10],
            'NumRotatableBonds': ['max', 15]
        }

        print("\\n-----------------------------------\\n\\nMolecule properties:\\n")

        def count_carbons(formula):
            # CCD formulas look like 'C10 H11 N3 O'. Match whole tokens so that
            # CL, CA, CU and the like are not read as carbon, and treat a bare
            # 'C' as one. A formula with no carbon at all (ZN, MG, O4 S) gives
            # zero rather than raising.
            for token in (formula or '').split():
                match = re.fullmatch(r'C(\\d*)', token)
                if match:
                    return int(match.group(1) or 1)
            return 0

        def check_rules(values, rules):
            status = True
            for k, (rule_type, limit) in rules.items():
                if k == 'NumC':
                    values[k] = count_carbons(cif.formula)
                elif values.get(k) is None:
                    return False
                if rule_type == 'max':
                    if values[k] > limit:
                        status = False
                elif rule_type == 'min':
                    if values[k] < limit:
                        status = False
                elif rule_type == 'range':
                    low, high = limit
                    if not (low <= values[k] <= high):
                        status = False
            return status

        # === Main Code ===
        cif = ccd_reader.read_pdb_cif_file('${cifFile}').component
        cif_text = cif.ccd_cif_block.as_string()
        values = {'CCDID': cif.id}

        # Descriptors
        desc_sources = {
            'SYSTEMATIC NAME': 'OpenEye OEToolkits',
            'SMILES_CANONICAL': 'OpenEye OEToolkits',
            'InChI': 'InChI',
            'InChIKey': 'InChI'
        }
        for desc in cif.descriptors:
            if desc_sources.get(desc.type) == desc.program:
                if desc.type == 'SMILES_CANONICAL':
                    values[desc.type] = desc.value.replace('%10', ' ').replace('"', '').replace("'", '')
                else:
                    values[desc.type] = desc.value.replace('%10', ' ')

        # Synonyms and formal charge
        match = re.findall(r".*ChEMBL 'Research Code.*\\n", cif_text) + re.findall(r".*ChEMBL 'United States Accepted Names.*\\n", cif_text)
        values['Synonyms'] = ' ; '.join([i.split()[1] for i in match])
        values['formula'] = cif.formula
        values['formal_charge'] = re.search('_chem_comp.pdbx_formal_charge.*\\n', cif_text).group().split()[-1]

        # Fragments
        fragment_library = FragmentLibrary()
        matches = cif.library_search(fragment_library)
        values['fragments'] = ' ; '.join(fragment.name for fragment in cif.fragments)

        # PhysChem properties
        property_limits = {
            'exactmw': ['Molecular weight', float],
            'NumAtoms': ['Atoms', int],
            'NumHeavyAtoms': ['Heavy atoms', int],
            'tpsa': ['TPSA', float],
            'CrippenClogP': ['Clog P', float],
            'CrippenMR': ['Molecular refractivity', float],
            'NumHBD': ['H donors', int],
            'NumHBA': ['H acceptors', int],
            'NumRotatableBonds': ['Rotatable bonds', int],
            'NumRings': ['Rings', int],
            'NumAromaticRings': ['Aromatic rings', int],
            'NumHeterocycles': ['Heterocycles', int],
            'NumHeteroatoms': ['Heteroatoms', int],
            'NumAtomStereoCenters': ['Atom stereo centers', int],
        }
        for prop in property_limits:
            values[prop] = cif.physchem_properties.get(prop, '')

        # QED and SA score
        try:
            mol = Chem.MolFromSmiles(values.get('SMILES_CANONICAL', ''))
            values['QED'] = round(QED.qed(mol), 3) if mol else ''
            property_limits['QED'] = ['QED', float]
            values['SA'] = round(sascorer.calculateScore(mol), 3) if mol else ''
            property_limits['SA'] = ['SA', float]
        except Exception:
            values['QED'] = ''
            values['SA'] = ''

        # Oiister
        oiister = pd.read_csv('/app/utils/components_oiister.csv', usecols = ['CCD ID', 'category'], dtype = {'CCD ID': str}, na_filter = False)
        try:
            values['Oiister'] = oiister[oiister['CCD ID'] == '${lig_id}']['category'].values[0]
        except IndexError:
            values['Oiister'] = ''
        property_limits['Oiister'] = ['Oiister', str]

        # Drug-likeness check
        if all(values.get(k) == '' for k in property_limits):
            print("\\n    No properties found.")
            druglike = False
        else:
            for k, (label, dtype) in property_limits.items():
                val = values[k]
                if val:
                    val_str = f"{val:.3f}" if dtype == float else f"{val}"
                    print(f"    {label:<22s} {val_str:>8s}")

            if any(values.get(k) == '' for k in property_limits):
                print("\\n    Not all properties found.")
                druglike = False

        print("\\nDrug-likeness rules check:\\n")

        for rule_name, rules in [('Lipinski', lipinski_rules), ('Ghose', ghose_rules), ('Veber', veber_rules), ('RO3', rule_of_three), ('Muegge', muegge_rules)]:
            try:
                values[rule_name] = 'Yes' if check_rules(values, rules) else 'No'
                print(f"\\t{rule_name:<10s} : {values[rule_name]}")
            except Exception:
                pass          
        
        # Write data file
        with open('${lig_id}_pdbechem.dat', 'w') as f:
            f.write(''.join(f'{k:30s} {v}\\n' for k, v in values.items()))

        print("\\n-----------------------------------\\n")

        # External IDs
        ids = cif.fetch_external_mappings()
        if ids:
            ex = ['ChEMBL', 'DrugBank', 'ChEBI', 'ZINC', 'Rhea', 'PubChem', 'BindingDb', 'SureChEMBL']
            tmp = '\\n'.join(f'{i[0]:<15s} {i[1]}' for i in ids if i[0] in ex)
            if tmp:
                print("    Ligand found in other databases.")
                with open('${lig_id}_ligandIDs.list', 'w') as f:
                    f.write(tmp)
        else:
            print("    Ligand not found in other databases.")
    
        """   
}

// 3. partial charges
process partial_charges {

    // In Bash, using ChargeFW2
    // Compute the partial charges of the ligand using ChargeFW2
    tag "${lig_id}"

    label 'withdocker'
    errorStrategy 'ignore'

    input:
        tuple val(lig_id), path(sdfFile)

    output:
        path 'charges/*', optional: true
        tuple val(lig_id), stdout, emit: log


    script:
    """
        mkdir charges
        
        log=`chargefw2 --mode charges --input-file ${sdfFile} --chg-out-dir ./charges || true`

        if [ -z "\$(ls -A charges)" ]
        then
            echo "    No partial charges calculated."
            rm -r charges
        else
            echo "    Partial charges calculated."
            echo "\$log" > ./charges/${lig_id}_charges.log
            chmod -R 777 charges
        fi 
    """
}

// 4. protonate the smiles
process get_conformers {

    // In python3, using openbabel and rdkit
    // Protonate the ligand in SMILES format at physiological pH
    // Genererate 3D conformes in SDF file format

    label 'withdocker'
    tag "${lig_id}"
    errorStrategy 'ignore'

    input:
        tuple val(lig_id), path(pdbechemdat)

    output:
        path '*.sdf', optional: true
        tuple val(lig_id), stdout, emit: log


    script:
    """
        # grep smiles from the pdbechemdat file
        smiles=`grep "SMILES_CANONICAL" ${pdbechemdat} | awk '{print \$2}' || true`

        # check if smiles is empty
        if [ -z "\$smiles" ]
        then
            printf "    No SMILES found in the pdbechemdat file."
            exit 0
        fi

        # write smiles and name to a temporary file
        echo "\$smiles ${lig_id}" > ${lig_id}.smi

        # protonate the smiles at pH 7.4 and generate 3D conformers
        scrub.py ${lig_id}.smi --ph 7.4 -o ${lig_id}_conformers.sdf --num_etkdg_attempts 20 --min_output_confs 20 > ${lig_id}_conformers.log 2>&1 || true

        # check if the output file is empty
        if [ ! -s ${lig_id}_conformers.sdf ]
        then
            echo "    No conformers generated."
            rm -f ${lig_id}_conformers.sdf
        else
            echo "    Conformers generated."
        fi
        
    """
}

// 5. get list of complexes
process get_list_of_complexes {

    // In Bash, using the PDBe API
    // Get the list of PDB complexes from PDBe
    tag "${lig_id}"
    label 'withdocker'
    errorStrategy 'ignore'

    input:
        val(lig_id)

    output:
        path '*_pdbIDs.list'
        tuple val(lig_id), stdout, emit: log

 
    script:
    """
        `curl "https://www.ebi.ac.uk/pdbe/api/v2/pdb/compound/in_pdb/${lig_id}" | jq -r '"pdb_id,ligand_type,ligand_total_number,ligand_distinct_number", (."${lig_id}"[] | [.pdb_id,.ligand_type,.ligand_total_number,.ligand_distinct_number] | join(","))' > ${lig_id}_pdbIDs.list || true`

        if [ -s ${lig_id}_pdbIDs.list ]
        then
                printf "    PDB complexes containing ligand found."
        else
                printf "    Ligand not found in PDB complexes."
        fi
    """
}

process report_log {

    // copy all logs in a file
    tag "${lig_id}"
    errorStrategy 'ignore'

    input:
        tuple val(lig_id), val(status)

    output:
        path('*.log')


    script:
    """
    exec > ${lig_id}.log 2>&1

    echo "3 D B I O I N F O   P I P E L I N E"
    echo "==================================="
    echo "Ligand : ${lig_id}"
    echo
    echo "-----------------------------------"
    echo
    echo "${status}" 
    echo
    echo "==================================="
    echo
    echo "Completed at   : \$(date '+%Y-%m-%d %H:%M:%S')"
    echo

    find ${params.outdir}/${lig_id[0]}/${lig_id} -type f -empty -delete

    """
}
