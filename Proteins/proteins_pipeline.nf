#!/usr/bin/env nextflow

nextflow.enable.dsl=2

//--------------------------//
//         WORKFLOW         //
//--------------------------//

workflow {

    prot_ch = Channel
        .fromPath(params.list)
        .splitText()
        .map { it.trim().toUpperCase() }
        .filter { it }

    // 1. Get basic information (Date, Org. sci. n., genes, description)
    get_basic_info(prot_ch)

    passed_ch = get_basic_info.out.log
        .filter { uniprot_id, status -> !status.contains("Verify") }
        .map { uniprot_id, status -> uniprot_id }

    // 2. Get the list of pdb complexes
    get_list_of_complexes(passed_ch)

    // 3. Get the activity
    get_activity(passed_ch)

    // 4. Calculate PSS
    calculate_pss(passed_ch)

    // 5. Get binding sites
    get_binding_sites(passed_ch)

    // 6. Run DoGSite3 on the best-coverage complex (ProteinsPlus API)
    dogsite_input_ch = get_list_of_complexes.out[1]
        .map { f -> tuple(f.name.replace('_complexes.tsv', ''), f) }
    run_dogsite3(dogsite_input_ch)

    log_ch = get_basic_info.out.log
        .join(get_list_of_complexes.out.log, remainder: true)
        .join(get_activity.out.log, remainder: true)
        .join(calculate_pss.out.log, remainder: true)
        .join(get_binding_sites.out.log, remainder: true)
        .join(run_dogsite3.out.log, remainder: true)
        .map { uniprot_id, s1, s2, s3, s4, s5, s6 ->
                def logs = [s1, s2, s3, s4, s5, s6].findAll { it != null }
                tuple(uniprot_id, logs.join(''))
        }
    report_log(log_ch)
}

//--------------------------//
//        PROCESSES         //
//--------------------------//

// 1. Get basic information
process get_basic_info {

    // In python3, using UniProtKB
    // Get the genes, names, description, ...

    label 'withdocker'
    tag "${uniprot_id}"
    errorStrategy 'ignore'

    input:
        val(uniprot_id)

    output:
        path '*_uniprot_data.dat', optional: true
        tuple val(uniprot_id), stdout, emit: log


    script:
    """
        #!/usr/bin/python3

        import requests

        def get_nested(dic, keys, default=''):
            if 'isoforms' in keys:
                try:
                    dic = [v for v in dic[keys[0]] if v['commentType'] == 'ALTERNATIVE PRODUCTS'][keys[1]][keys[2]]
                    return dic
                except:
                    return default
                    
            for k in keys:
                if isinstance(dic, dict) and k in dic:
                    dic = dic[k]
                elif isinstance(dic, list) and isinstance(k, int) and len(dic) > k:
                    dic = dic[k]
                else:
                    return default
            return dic

        url = f"https://rest.uniprot.org/uniprotkb/${uniprot_id}"

        response = requests.get(url)

        to_write = ''
        to_print = ''
        if response.status_code == 200:
            dic = response.json()
            
            fields = [
                ('UniProtKb ID', ['uniProtkbId']),
                ('Organism scientific name', ['organism', 'scientificName']),
                ('Protein description', ['proteinDescription', 'recommendedName', 'fullName', 'value']),
                ('Protein description', ['proteinDescription', 'submissionNames', 0, 'fullName', 'value']),
                ('Genes', ['genes', 0, 'geneName', 'value']),
                ('Information', ['comments', 0, 'texts', 0, 'value']),
                ('Class', ['keywords']),
                ('Isoforms', ['comments', 0, 'isoforms']),
                ('EC numbers', ['proteinDescription', 'recommendedName', 'ecNumbers', 0, 'value']),
                ('Pfam', ['uniProtKBCrossReferences'])
            ]

            used_desc = False
            for label, path in fields:
                value = get_nested(dic, path)
                if label == 'Protein description':
                    if used_desc or not value:
                        continue
                    used_desc = bool(value)
                elif label == 'Class' and value:
                    value = ', '.join([v['name'] for v in value if v['category'] == 'Molecular function'])
                elif label == 'Isoforms' and value:
                    value = ', '.join([f"{v['isoformIds'][0]}: {v['name']['value']}" for v in value])
                elif label == 'Pfam' and value:
                    try:
                        value = [f['id'] for f in dic['uniProtKBCrossReferences'] if f['database'] == 'Pfam'][0]
                    except (KeyError, IndexError):
                        value = ''
                if value:
                    to_write += f"{label:30s} {value:<100s}\\n"

        elif response.status_code == 503:
            to_print = 'UniProtKB not available. '
        elif response.status_code == 410:
            to_print = 'Removed from UniProtKB. '
        elif response.status_code in (400, 404):
            to_print = 'Verify UniProt ID. '

        if to_write:
            with open('${uniprot_id}_uniprot_data.dat', 'w') as OUT:
                OUT.write(to_write)
            print('    Found UniProt Data.')
        else:
            print(f'    {to_print}No UniProt Data found.')
    """
}

// 2. Get the list of pdb complexes
process get_list_of_complexes {

    // In python3, using PDBe API
    // Get the PDB complexes list
    // Get the ligands and binding sites of these complexes

    label 'withdocker'
    tag "${uniprot_id}"
    errorStrategy 'ignore'
    
    input:
        val(uniprot_id)

    output:
        tuple val(uniprot_id), stdout, emit: log
        path '*_complexes.tsv', optional: true


    script:
        """
        #!/usr/bin/python3

        import requests
        import pandas as pd
        
        url = 'https://www.ebi.ac.uk/pdbe/api/v2/mappings/best_structures/${uniprot_id}'
        response = requests.get(url)

        if response.status_code == 200:
            dic = response.json()['${uniprot_id}']

            try:
                df = pd.DataFrame(dic).sort_values(by = ['pdb_id', 'chain_id', 'coverage'])[['pdb_id', 'entity_id', 'chain_id', 'coverage', 'experimental_method', 'resolution', 'start', 'end', 'unp_start', 'unp_end']]
                entity_column = True
            except KeyError:
                df = pd.DataFrame(dic).sort_values(by = ['pdb_id', 'chain_id', 'coverage'])[['pdb_id', 'chain_id', 'coverage', 'experimental_method', 'resolution', 'start', 'end', 'unp_start', 'unp_end']]
                entity_column = False

            url = "https://www.ebi.ac.uk/pdbe/api/v2/uniprot/ligand_sites/${uniprot_id}"
            response = requests.get(url)

            if response.status_code == 200:
                dic = response.json()['${uniprot_id}']
                
                all_news = []
                for access in dic['data']:
                    for entry in access['residues']:
                        for pdbs in entry['interactingPDBEntries']:
                            new = pdbs.copy()
                            new['contact_residues_index'] = str(entry['startIndex'])
                            new['contact_residues'] = entry['startCode']
                            new['uniprot_id'] = access['accession']
                            new['lig_name'] = access['name']
                            all_news.append(new)

                if all_news:
                    DF = pd.DataFrame(all_news)
                    DF = DF.groupby(['pdbId', 'entityId', 'chainIds', 'uniprot_id', 'lig_name'], as_index=False).agg(','.join)
                    DF.rename(columns={'pdbId': 'pdb_id', 'entityId': 'entity_id', 'chainIds': 'chain_id'}, inplace=True)
                    
                    if entity_column:
                        merge = pd.merge(
                            df,
                            DF,
                            how="left",
                            on=['pdb_id', 'entity_id', 'chain_id']
                        )[['pdb_id', 'chain_id', 'coverage', 'experimental_method', 'resolution', 'start', 'end', 'unp_start', 'unp_end', 'uniprot_id', 'lig_name', 'contact_residues', 'contact_residues_index']]
                    else:
                        merge = pd.merge(
                                df,
                                DF,
                                how="left",
                                on=['pdb_id', 'chain_id']
                            )[['pdb_id', 'chain_id', 'coverage', 'experimental_method', 'resolution', 'start', 'end', 'unp_start', 'unp_end', 'uniprot_id', 'lig_name', 'contact_residues', 'contact_residues_index']]
                else:
                    merge = df[['pdb_id', 'chain_id', 'coverage', 'experimental_method', 'resolution', 'start', 'end', 'unp_start', 'unp_end']]

                if len(merge) > 0:
                    merge.to_csv('${uniprot_id}_complexes.tsv', sep = '\\t', index = False)
                    print(f'    Found {len(merge['pdb_id'].unique())} complexes.')
                else:
                    print('    Complexes data not found.')
            elif not df.empty:
                df.to_csv('${uniprot_id}_complexes.tsv', sep = '\\t', index = False)
                print(f'    Found {len(df['pdb_id'].unique())} complexes.')
            else:
                print('    Complexes data not found.')
        else:
            print('    Complexes data not found.')

        """
}

// 3. Calculate PSS
process calculate_pss {

    // In python3, using PDBe API, using PSS
    // For each complex get the chain of the protein
    // Run PSS using the list of complexes and chains (remove those not working)

    label 'withdocker'
    // label 'slurm_job'
    tag "${uniprot_id}"
    errorStrategy 'ignore'

    input:
        val(uniprot_id)

    output:
        path 'pss/*', optional: true
        tuple val(uniprot_id), stdout, emit: log


    script:
    """
        #!/usr/bin/python3
        
        import re, os, requests, shutil
        from random import sample
        from subprocess import run, PIPE
        from time import sleep

        def run_pss(structlist_path):
            os.makedirs('pss', exist_ok=True)
            command = ['/app/PSS/pss', '--structlist', structlist_path, '--project', 'pss', '--superp', '--report', '--cartstat', '--dihestat']
            with open('pss/pss.log', 'w') as log:
                p = run(command, stdout=log, stderr=PIPE)

            try:
                with open('pss/superp/theseus.log', 'r') as f:
                    theseus_log = f.read()
                
                if 'ERROR1122' in theseus_log:     
                    return p.stderr.decode() + theseus_log
                else:
                    return p.stderr.decode()
            except FileNotFoundError:
                return p.stderr.decode()

        url = f'https://www.ebi.ac.uk/pdbe/api/v2/uniprot/${uniprot_id}'

        for i in range(3):
            try:
                response = requests.get(url, timeout=15)
                r = True
                break
            except requests.exceptions.Timeout:
                r = False
                sleep(5)

        if r and response.status_code == 200:
            dic = response.json()['${uniprot_id}']
            
            to_write = []
            for m in dic['mappings']:                           # For each PDB complex get the chain of the protein
                for s in m['segments']:
                    try:
                        if len(s['chain_id'][0]) == 1:
                            to_write.append(f"{m['entry_id']} {s['chain_id'][0]}")
                    except KeyError:
                        continue

            to_write = list(set(to_write))
            
            if len(to_write) > 200: to_write = sample(to_write, 200)

            if len(to_write) > 1:
                structlist = '\\n'.join(to_write) + '\\n'
                pdbs = [line.split()[0] for line in to_write]

                # Download PDBs before (avoid problems with PDB non existing)
                workingPDBs = []
                for pdb in pdbs:
                    response = requests.get(f"https://www.ebi.ac.uk/pdbe/entry-files/download/pdb{pdb}.ent")
                    if response.status_code == 200 and 'html' not in response.text:
                        workingPDBs.append(pdb)
                        with open(f'{pdb.upper()}.pdb', 'w') as f: f.write(response.text)
                
                # Adapter structlist pour ne garder que les PDBs effectivement présents
                structlist = '\\n'.join([line for line in to_write if line.split()[0] in workingPDBs]) + '\\n'

                if len(workingPDBs) > 1:
                    with open('structlist.dat', 'w') as f:
                        f.write(structlist)
                    err = run_pss('structlist.dat')

                    # Correction si PDB manquant
                    while 'is not present on the PDB server' in err or 'ERROR1122' in err:
                        if 'ERROR1122' in err:
                            failed_pdb = re.findall("'.*pdb", err)[0].replace("'", '').replace('.pdb', '')
                            pdb_id = f'{failed_pdb[:4].lower()} {failed_pdb[4:]}'
                        else:
                            pdb_id = err.split()[1].lower()

                        structlist = re.sub(f'{pdb_id}.*\\n', '', structlist)

                        if len(structlist.strip().splitlines()) > 1:
                            shutil.rmtree('pss', ignore_errors=True)
                            with open('structlist.dat', 'w') as f:
                                f.write(structlist)
                            err = run_pss('structlist.dat')
                        else:
                            print('    Only one structure. No PSS calculated.')
                            break

                    if not err or 'Use of uninitialized value in concatenation' in err:

                        print('    PSS calculated.')
                        tmp = os.system('chmod -R 777 pss')
                    else:
                        print(f'    {err}. No PSS calculated.')
                else:
                    print('    Only one structure. No PSS calculated.')
            else:
                print('    Only one structure. No PSS calculated.')
        else:
            print('    Not able to retrieve structures.')

    """
}

// 4. Get the activity
process get_activity {

    // In python3, using chembl api
    // Get the target accession in ChEMBL
    // Get binding assays with this target
    // Filter to IC50, EC50, Kd, Ki in nM
    // For each molecule, determine if it is active or not

    label 'withdocker'
    // label 'slurm_job'
    tag "${uniprot_id}"
    errorStrategy 'ignore'

    input:
        val(uniprot_id)

    output:
        path '*_activity.csv', optional: true
        tuple val(uniprot_id), stdout, emit: log


    script:
    """
    #!/usr/bin/python3

    import random, requests
    import pandas as pd
    import numpy as np

    url = f'https://www.ebi.ac.uk/chembl/api/data/target?target_components__accession=${uniprot_id}&format=json'
    response = requests.get(url)

    alleged = False

    if response.status_code == 200:
        dic = response.json()

        try:
            chembl_id = [d['target_chembl_id'] for d in dic['targets'] if d['target_components'][0]['relationship'] in ['SINGLE PROTEIN', 'PROTEIN SUBUNIT']]

            thresholdOfActivity = 10000
            thresholdOfInactivity = 100000

            bioactives = pd.read_csv('/app/utils/chembl_35_bioactives_homosapiens.csv')

            DF = bioactives[bioactives['target_chembl_id'].isin(chembl_id)].sort_values(by=['molecule_chembl_id','standard_value'], ascending=False)
            testedMols = set(DF['molecule_chembl_id'].to_list())
            
            DF = DF.query("standard_type.isin(['IC50', 'Kd', 'Ki']) and not pchembl_value.isna()").reset_index(drop = True)
            
            if not DF.empty:
                DF.drop_duplicates(subset='molecule_chembl_id', keep="first", inplace=True)

                DF['Activity'] = None
                DF.loc[DF['standard_value'] <= thresholdOfActivity, 'Activity'] = 'Active'
                DF.loc[DF['standard_value'] >= thresholdOfInactivity, 'Activity'] = 'Inactive'
                DF = DF[~DF['Activity'].isnull()][['molecule_chembl_id', 'Activity']].reset_index(drop = True)

                print(f'    Found {DF[DF["Activity"] == 'Active'].shape[0]} actives and {DF[DF["Activity"] == 'Inactive'].shape[0]} inactives from binding affinity data.')

                if DF[DF["Activity"] == 'Active'].shape[0] > 0:
                    alleged = True
            else:
                print('    Binding affinity data not found.')

        except IndexError:
            print('    Binding affinity data not found.')
    
    if alleged:

        descriptors = pd.read_csv("/app/utils/chembl_35_descriptors.csv")
        properties = ['HeavyAtoms', 'MW', "ChargeNeutralize", "ChargepH7.4", "LogP",  "Aromaticity",  "RotBonds" , "HBA",  "HBD",  "TPSA" , "fCsp3"]

        # Create virtual negatives

        ratioNegativesPositives = 300

        numMolsRandom = DF[DF["Activity"] == 'Active'].shape[0]*ratioNegativesPositives - DF[DF["Activity"] == 'Inactive'].shape[0]
        candidates = [mol for mol in descriptors['chembl_id'].to_list() if mol not in testedMols]
        
        if len(candidates) < numMolsRandom:
            virtualNegatives = candidates
        else:
            virtualNegatives = random.sample(candidates, numMolsRandom)

        # Pick best virtual negatives

        def normalize_property(A, D, prop):
            # Normalization by min-max method
            min_val = min(A[prop].min(), D[prop].min())
            A[prop] -= min_val
            D[prop] -= min_val
            max_val = max(A[prop].max(), D[prop].max())
            if max_val == 0: max_val = 1
            A[prop] /= max_val
            D[prop] /= max_val
            
        def normalize(A, D, properties=properties):
            # Loop to normalize all the molecular descriptors
            for prop in properties:
                normalize_property(A, D, prop)

        def distance(x, y, properties=properties):
            # Euclidean distance between active and decoy sets for each molecular descriptor. Aromaticity has a higher weight to add a penalization in case of huge differences
            d = 0
            for prop in properties:
                weight = 1.
                d += weight * (x[prop] - y[prop])**2
            return np.sqrt(d)

        def matching(A, D, top = 100, properties=properties):
            # Extract relevant property values as NumPy arrays
            A_vals = A[properties].values
            D_vals = D[properties].values
            D_ids = D["chembl_id"].values  # keep in sync with D_vals

            dfkeep = []

            for i in range(A_vals.shape[0]):
                a = A_vals[i]

                # Vectorized Euclidean distance from a to all rows in D
                diff = D_vals - a  # shape: (D_rows, len(properties))
                dists = np.sqrt(np.sum(diff ** 2, axis=1))  # shape: (D_rows,)

                dists[dists == 0] = 1000

                # Get indices of top-N closest compounds
                top_indices = np.argpartition(dists, top)[:top]

                # Collect chembl_ids
                dfkeep.extend(D_ids[top_indices])

                # Drop selected rows from D_vals and D_ids
                mask = np.ones(D_vals.shape[0], dtype=bool)
                mask[top_indices] = False
                D_vals = D_vals[mask]
                D_ids = D_ids[mask]
            
            return dfkeep

        A = descriptors[descriptors['chembl_id'].isin(DF[DF['Activity'] == 'Active']['molecule_chembl_id'])].reset_index(drop = True)
        D = descriptors[descriptors['chembl_id'].isin(virtualNegatives)].reset_index(drop = True)
        normalize(A,D)
        D_new = matching(A, D)
        D_new = [c for c in D_new if type(c) == str]
        
        if D_new:
            ALL = pd.concat([DF, pd.DataFrame(zip(D_new, ['Alleged']*len(D_new)), columns=DF.columns)])
            ALL.to_csv('${uniprot_id}_activity.csv', index = False)

            print(f'    Added {len(D_new)} alleged inactives.')
        else:
            print(f'    No alleged inactives added.')

    """
}

// 5. Get binding sites
process get_binding_sites {

    // In python3, using BioLiP
    // Get all the binding sites in BioLip for the current UniProt ID

    label 'withdocker'
    tag "${uniprot_id}"
    errorStrategy 'ignore'

    input:
        val(uniprot_id)

    output:
        path '*_binding_sites.*', optional: true
        tuple val(uniprot_id), stdout, emit: log


    script:
    """
    #!/usr/bin/python3

    import pandas as pd

    columns = ['PDB ID','Receptor chain','Resolution','Binding site number code','CCD ID','Ligand chain','Ligand serial number','Binding site residues','Re-numbered binding site residues','Catalytic site residues','Re-numbered catalytic site residues','EC number','GO terms','Binding affinity','Binding MOAD affinity','PDBbind-CN affinity','BindingDB affinity','UniProt ID','PubMed ID','Residue sequence number of the ligand','Receptor sequence']
    DF = pd.read_table('/app/utils/BioLiP.txt.gz', names=columns, sep='\t', low_memory=False)[['PDB ID','Receptor chain','Resolution','Binding site number code','CCD ID','Ligand chain','Ligand serial number','Binding site residues','UniProt ID']]

    #with open('/app/utils/excluded_molecules.list', 'r') as f:
    #    excluded = f.read().strip().split()
    #excluded.append('peptide')

    #DF = DF[~DF['CCD ID'].isin(excluded)]
    DF = DF[DF['UniProt ID'] == '${uniprot_id}'].reset_index(drop=True)[['PDB ID','Receptor chain','Resolution','Binding site number code','CCD ID','Ligand chain','Ligand serial number','Binding site residues']]
    DF = DF.drop_duplicates(subset = ['Binding site residues'])[['Binding site number code', 'Binding site residues']]
    DF['Binding site residues'] = DF.groupby('Binding site number code')['Binding site residues'].transform(' '.join).apply(lambda x: x.split(' '))

    dic = DF.drop_duplicates(subset = ['Binding site residues']).set_index('Binding site number code').T.reset_index(drop = True).to_dict()
    counts = {}
    for key, value in dic.items():
        l = DF[DF['Binding site number code'] == key].shape[0]
        counts[key] = {i : round(value[0].count(i)/l, 2) for i in value[0]}

    binding_sites = pd.DataFrame(counts)
    binding_sites.index.name = 'Residue'

    if not binding_sites.empty:
        binding_sites.to_csv('${uniprot_id}_binding_sites.csv')
        print(f'    Found {len(binding_sites.columns)} binding sites.')
    else:
        print('    Binding sites data not found.')

    """
}

// 6. Run DoGSite3 on the best-coverage complex found above (ProteinsPlus API)
process run_dogsite3 {

    // In python3, using the ProteinsPlus DoGSite3 REST API
    // (https://proteins.plus/help/dogsite3_rest)
    // Picks the complex with the highest coverage (ties broken by best
    // resolution) from the *_complexes.tsv produced by get_list_of_complexes,
    // and runs pocket/druggability prediction on it.
    
    tag "${uniprot_id}"
    label 'withdocker'
    errorStrategy 'ignore'

    input:
        tuple val(uniprot_id), path(complexes_tsv)

    output:
        path '*_dogsite3.tsv', optional: true
        tuple val(uniprot_id), stdout, emit: log

    script:
    """
        #!/usr/bin/python3

        from time import sleep
        import requests, urllib
        import pandas as pd

        df = pd.read_csv("${complexes_tsv}", sep='\\t')

        if df.empty:
            print("    No complexes available for DoGSite3.")
        else:
            df['resolution_sort'] = pd.to_numeric(df['resolution'], errors='coerce')
            best = df.sort_values(
                by=['coverage', 'resolution_sort'],
                ascending=[False, True]
            ).iloc[0]
            pdb_id = str(best['pdb_id']).lower()

            headers = {'Accept': 'application/json', 'Content-Type': 'application/json'}
            data = '{"dogsite3":{"pdbCode":"%s","analysisDetail":"0","bindingSitePredictionGranularity":"1","ligand":"","chain":"","ligandBias":"0"}}' % pdb_id

            job = requests.post('https://proteins.plus/api/dogsite3_rest', headers=headers, data=data)
            x = job.json()

            # 200 = job already exists (cached), 202 = job accepted, still running.
            if x.get('status_code') in (200, 202) and 'location' in x:
                y = {}
                for z in range(0, 30):   # up to 30 x 5s = 150s
                    response = requests.get(x['location'])
                    y = response.json()
                    if y.get('status_code') == 200 and 'result_table' in y:
                        break
                    if y.get('status_code') not in (200, 202):
                        break   # real failure (e.g. "Job loading error"), stop polling
                    sleep(5)

                try:
                    urllib.request.urlretrieve(y['result_table'], "${uniprot_id}_dogsite3.tsv")
                    print(f"    DoGSite3 pockets retrieved for {pdb_id}.")
                except KeyError:
                    print(f"    DoGSite3 job for {pdb_id} did not complete in time or failed: {y}.")
            else:
                print(f"    DoGSite3 job for {pdb_id} could not be submitted: {x}.")
        """
}

// 7. Report log
process report_log {

    // copy all logs in a file
    tag "${uniprot_id}"
    errorStrategy 'ignore'

    input:
        tuple val(uniprot_id), val(status)

    output:
        path('*.log')


    script:
    """
    exec > ${uniprot_id}.log 2>&1

    echo "3 D B I O I N F O   P I P E L I N E"
    echo "==================================="
    echo "UniProt ID : ${uniprot_id}"
    echo
    echo "-----------------------------------"
    echo
    echo "${status}" 
    echo "==================================="
    echo
    echo "Completed at   : \$(date '+%Y-%m-%d %H:%M:%S')"
    echo

    find ${params.outdir}/${uniprot_id[0]}/${uniprot_id} -type f -empty -delete
    """
}
