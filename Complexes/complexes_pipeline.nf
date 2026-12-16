#!/usr/bin/env nextflow

nextflow.enable.dsl=2

//--------------------------//
//         WORKFLOW         //
//--------------------------//

workflow {

    pdb_ch = Channel
        .fromPath(params.list)
        .splitText()
        .map { it.trim() }  
        .filter { it }
    
    // 1. Get original coordinates
    download_original_coordinates(pdb_ch)

    passed_ch = download_original_coordinates.out.log
        .filter { pdb_id, status -> status.contains("mmCIF file found") }
        .map { pdb_id, status -> pdb_id }

    // 2. Analyse protein content
    analyse_structure_content(passed_ch.join(download_original_coordinates.out.cif_file))

    passed_ch = analyse_structure_content.out.log
        .filter { pdb_id, status -> status.contains("is OK") }
        .map { pdb_id, status -> pdb_id }

    // 3. Identify ligand(s) and bound molecule(s)
    identify_ligands(passed_ch.join(analyse_structure_content.out.cif_file))

    // 4. First quality check
    first_quality_check(passed_ch.join(analyse_structure_content.out.cif_file.join(identify_ligands.out.ligand_files)))

    passed_ch = first_quality_check.out.log
        .filter { pdb_id, status -> status.contains("is OK") }
        .map { pdb_id, status -> pdb_id }

    // 5. Write ligand files
    create_ligand_file(passed_ch.join(download_original_coordinates.out.pdb_file.join(first_quality_check.out.ligand_files)))

    // 6. Identify reaction if covalent
    identify_reaction_ch = download_original_coordinates.out.cif_file.join(create_ligand_file.out.ligandcif_files.join(identify_ligands.out.potentialLink))
    identify_reaction(identify_reaction_ch)

    // 7. Ligand quality check
    ligand_quality_check(identify_reaction.out.covalentLinks.join(first_quality_check.out.ligand_files))
    
    passed_ch = ligand_quality_check.out
        .filter { pdb_id, complexcif, boundMolecules, status -> status.contains("is OK") }

    // 8. Second quality check
    second_quality_check(passed_ch)

    passed_ch = second_quality_check.out.secondQuality
        .filter { pdb_id, boundMolecules, status -> status.contains("is OK") }
        .map { pdb_id, boundMolecules, status -> pdb_id }

    // 9. Calculate EDIA
    calculate_EDIAm(passed_ch.join(second_quality_check.out.files))

    passed_ch = calculate_EDIAm.out.log
        .filter { pdb_id, status -> !status.contains("is not OK") }
        .map { pdb_id, status -> pdb_id }
    
    // 10. Third quality check
    third_quality_check(passed_ch.join(calculate_EDIAm.out.calculateEDIA.join(second_quality_check.out.secondQuality)))

    passed_ch = third_quality_check.out.log
        .filter { pdb_id, status -> status.contains("is OK") }
        .map { pdb_id, status -> pdb_id }

    // 11. Get mutations and PTM
    get_mutations_ptm(passed_ch.join(third_quality_check.out.closeResidues))

    // 12. Get binding affinity values
    get_bioactivity(passed_ch.join(create_ligand_file.out.ligandcif_files.join(analyse_structure_content.out.uniprotList)))

    // 13. Retrieve ProToss
    retrieve_PROTOSS_files(passed_ch)

    // 13b. Run SIENA (ProteinsPlus API)
    run_siena(passed_ch.join(first_quality_check.out.ligand_files))

    // 13c. Run PoseEdit (ProteinsPlus API)
    run_poseedit(passed_ch.join(first_quality_check.out.ligand_files))

    // 14. Get PDB REDO files
    retrieve_PDBREDO_files(passed_ch)

    // 15. Get ligand pose similarity
    ligand_poses_similarity(passed_ch.join(first_quality_check.out.ligand_files.join(third_quality_check.out.closeResidues)))

    // 16. Get missing residue closed to ligand
    get_missing_residues(passed_ch.join(download_original_coordinates.out.cif_file.join(third_quality_check.out.closeResidues)))

    // 17. Calculate PLIP interactions from the ProToss complex.
    // The ligand identities come from bound_molecules.csv (molecule_type == 'Ligand'),
    calculate_PLIP_interactions(
        retrieve_PROTOSS_files.out.protossComplex
            .map { pdb_id, protossPdb, ligandSdf -> tuple(pdb_id, protossPdb) }
            .join(first_quality_check.out.ligand_files)
    )

    files_log = get_bioactivity.out.log
        .join(retrieve_PROTOSS_files.out.log, remainder:true)
        .join(run_siena.out.log, remainder:true)
        .join(run_poseedit.out.log, remainder:true)
        .join(retrieve_PDBREDO_files.out.log, remainder:true)
        .join(get_missing_residues.out.log, remainder: true)
        .join(calculate_PLIP_interactions.out.log, remainder:true)
        .map { pdb_id, s1, s2, s3, s4, s5, s6, s7 ->
            def logs = [s1, s2, s3, s4, s5, s6, s7].findAll { it != null }
            tuple(pdb_id, 'Get files and binding affinity:\n\n' + logs.join(''))
        }

    passed_flag_ch = passed_ch.map { pdb_id -> tuple(pdb_id, true) }
    log_ch = download_original_coordinates.out.log
        .join(analyse_structure_content.out.log, remainder: true)
        .join(first_quality_check.out.log, remainder: true)
        .join(create_ligand_file.out.log
            .join(identify_reaction.out.log, remainder: true)
            .map { pdb_id, s1, s2 -> 
                def logs = [s1, s2].findAll { it != null }
                tuple(pdb_id, logs.join(''))
            },
            remainder: true)
        .join(ligand_quality_check.out.map { pdb_id, complexcif, boundMolecules, status -> tuple( pdb_id, status) }, remainder: true)
        .join(second_quality_check.out.secondQuality.map { pdb_id, boundMolecules, status -> tuple( pdb_id, status) }, remainder: true)
        .join(calculate_EDIAm.out.log
            .join(third_quality_check.out.log, remainder:true)
            .map { pdb_id, s1, s2 -> 
                def logs = [s1, s2].findAll { it != null }
                tuple(pdb_id, logs.join(''))
            },
            remainder: true)
        .join(files_log, remainder:true)
        .join(get_mutations_ptm.out.log, remainder:true)
        .map { pdb_id, s1, s2, s3, s4, s5, s6, s7, s8, s9 ->
                def logs = [s1, s2, s3, s4, s5, s6, s7, s8, s9].findAll { it != null }
                tuple(pdb_id, logs.join('\n-----------------------------------\n\n'))
        }
        .join(passed_flag_ch, remainder: true)

    rejected_ch = Channel.empty().mix(
        download_original_coordinates.out.log
            .filter { pdb_id, status -> !status.contains("mmCIF file found") }
            .map { pdb_id, status -> pdb_id },
        analyse_structure_content.out.log
            .filter { pdb_id, status -> !status.contains("is OK") }
            .map { pdb_id, status -> pdb_id },
        first_quality_check.out.log
            .filter { pdb_id, status -> !status.contains("is OK") }
            .map { pdb_id, status -> pdb_id },
        ligand_quality_check.out
            .filter { pdb_id, complexcif, boundMolecules, status -> !status.contains("is OK") }
            .map { pdb_id, complexcif, boundMolecules, status -> pdb_id },
        second_quality_check.out.secondQuality
            .filter { pdb_id, boundMolecules, status -> !status.contains("is OK") }
            .map { pdb_id, boundMolecules, status -> pdb_id },
        calculate_EDIAm.out.log
            .filter { pdb_id, status -> status.contains("is not OK") }
            .map { pdb_id, status -> pdb_id },
        third_quality_check.out.log
            .filter { pdb_id, status -> !status.contains("is OK") }
            .map { pdb_id, status -> pdb_id }
    )
    cleanup_rejected(rejected_ch)

    report_log(log_ch)
}   

//--------------------------//
//        PROCESSES         //
//--------------------------//

// cleanup process
process cleanup_rejected {
    cache false

    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
    val(pdb_id)

    script:
    """
    find ${params.outdir}/${pdb_id[1..2]}/${pdb_id} ! -name '${pdb_id}.log' -type f -exec rm -f {} +
    """
}

// 1. Get original coordinates
process download_original_coordinates {
 
    // In bash
    // Download the mmCIF file of the complex from PDBe
    // Download the PDB file of the complex if existing from PDBe
    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        val(pdb_id)
    
    output:
        tuple val(pdb_id), path('*_structure.cif'), emit: cif_file
        tuple val(pdb_id), path('*_structure.pdb'), emit: pdb_file
        tuple val(pdb_id), stdout, emit: log


    script:
    """
        curl "https://www.ebi.ac.uk/pdbe/entry-files/download/${pdb_id}.cif" --output ${pdb_id}_structure.cif

        if grep -q -i "404 - File not found" ${pdb_id}_structure.cif;
        then
            echo "mmCIF file not found. Please check the validity of the PDB ID."
            rm ${pdb_id}_structure.cif; touch ${pdb_id}_structure.cif
        elif grep -q "doctype html" ${pdb_id}_structure.cif;
        then
            echo "mmCIF does not exist. Please check the validity of the PDB ID."
            rm ${pdb_id}_structure.cif; touch ${pdb_id}_structure.cif
        else
            if [ -s ${pdb_id}_structure.cif ];
            then
                curl "https://www.ebi.ac.uk/pdbe/entry-files/download/pdb${pdb_id}.ent" --output ${pdb_id}_structure.pdb

                if grep -q -i "not found" ${pdb_id}_structure.pdb;
                then
                    echo "PDB file not found. mmCIF file found."
                    rm ${pdb_id}_structure.pdb; touch ${pdb_id}_structure.pdb
                else
                    if [ -s ${pdb_id}_structure.pdb ];
                    then
                        echo "PDB file found. mmCIF file found."
                    else
                        echo "PDB file empty. mmCIF file found."
                    fi
                fi
            else
                echo "mmCIF file empty."
            fi
        fi
    """
}

// 2. Analyse structure content
process analyse_structure_content {

    // In python3, using the pdbecif.mmcif_tools package
    // Get the deposition date, the experimental method, the list of UniProtIDs,
    // the number of proteins and the number of strands
    // Compare values to parameters

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif)
    
    output:
        tuple val(pdb_id), path(complexcif), emit: cif_file
        tuple val(pdb_id), path('*_uniprotID.list'), emit: uniprotList
        tuple val(pdb_id), stdout, emit: log


    script:
    """
    #!/usr/bin/python3

    import re, os, requests, sys
    from datetime import datetime
    import pandas as pd
    from pdbecif.mmcif_tools import MMCIF2Dict

    dic = MMCIF2Dict().parse('${complexcif}')[f'${pdb_id}'.upper()]

    date = dic['_pdbx_audit_revision_history']['revision_date']
    if isinstance(date, list):
        date = date[0]

    try:
        method = dic['_exptl']['method'].lower()
    except:
        if len(dic['_exptl']['method']) > 1:
            method = ', '.join(list(set([ m.lower() for m in dic['_exptl']['method']])))  

    try:
        # get organism scientific name _entity_src_gen.pdbx_gene_src_scientific_name
        organism = dic['_entity_src_gen']['pdbx_gene_src_scientific_name']
        if isinstance(organism, list):
            organism = ', '.join(list(set([ str(x).replace("'", '').replace('"', '') for x in organism])))
        else:
            organism = str(organism).replace("'", '').replace('"', '')
    except:
        organism = 'Unknown'

    try:
        # get hest expression system _entity_src_gen.pdbx_host_org_scientific_name
        expression_system = dic['_entity_src_gen']['pdbx_host_org_scientific_name']
        if isinstance(expression_system, list):
            expression_system = ', '.join(list(set([ str(x).replace("'", '').replace('"', '') for x in expression_system])))
        else:
            expression_system = str(expression_system).replace("'", '').replace('"', '')
    except:
        expression_system = 'Unknown'

    response = requests.get(f"https://www.ebi.ac.uk/pdbe/api/v2/mappings/uniprot/${pdb_id}")
    if response.status_code == 200:
        uniprotList = sorted([dbid for dbid in response.json()['${pdb_id}']['UniProt'].keys() if '_' not in dbid and '-' not in dbid])
    else:
        try:
            df = pd.DataFrame(dic['_struct_ref'])[['db_name', 'pdbx_db_accession']]
        except Exception as e:
            try:
                df = pd.DataFrame.from_records([dic['_struct_ref']])
            except KeyError:
                # structure is not valid
                df = pd.DataFrame(columns=['db_name', 'pdbx_db_accession'])

        uniprotList = sorted(list(set(df[df['db_name'] == 'UNP']['pdbx_db_accession'])))

    try:
        nProteins = len(set(dic['_struct_ref_seq']['ref_id']))
        nStrands = len(set(dic['_struct_ref_seq']['pdbx_strand_id']))
    except KeyError:
        nProteins = 0
        nStrands = 0

    with open('${pdb_id}_uniprotID.list', 'w') as f:
        f.write('\\n'.join(uniprotList))

    content_type = ' '.join(set(dic['_chem_comp']['type']))

    max_len = max(len(method), len(organism), len(expression_system))

    print("Structure check:")
    print(f"                        {'found':>{max_len}s}")
    print(f"    Nb protein(s)       {nProteins:>{max_len}d}")
    print(f"    Nb strand(s)        {nStrands:>{max_len}d}")
    print(f"    DNA/RNA             {'yes' if ' DNA' in content_type or ' RNA' in content_type else 'No':>{max_len}s}")
    print(f"    Transmembrane       {'yes' if 'transmembrane' in content_type.lower() else 'No':>{max_len}s}")

    print(f"    Organism            {organism:>{max_len}s}")
    print(f"    Expression system   {expression_system:>{max_len}s}")
    print(f"    Date                {date:>{max_len}s}")
    print(f"    Method              {method:>{max_len}s}")

    if 'x-ray' not in method or ',' in method or nProteins > ${params.maxProteins} or nProteins == 0:
        print("\\nStructure content check is not OK. ")
    else :
        print("\\nStructure content check is OK.")
    """
}

// 3. Identify ligand(s) and bound molecule(s)
process identify_ligands {
    
    // In python3, using the PDBe API
    // Get the bound molecules from PDBe
    // Check if a covalent bond exists
    // Compare the bound molecules to the excluded list to get ligands

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif)
    
    output:
        tuple val(pdb_id), path('*_bound_molecules.csv'), emit: ligand_files
        tuple val(pdb_id), stdout, emit: potentialLink

    
    script:
    """
        #!/usr/bin/python3

        import requests, os
        import pandas as pd
        from pdbecif.mmcif_tools import MMCIF2Dict

        with open('/app/utils/excluded_molecules.list', 'r') as IN:
            excluded = IN.read().split()

        response = requests.get('https://www.ebi.ac.uk/pdbe/api/v2/pdb/bound_molecules/${pdb_id}/')

        ligands = pd.DataFrame()
        if response.status_code == 200:

            dic = response.json()['${pdb_id}']

            DF = pd.concat(
                [
                    pd.DataFrame(d['composition']['ligands']).assign(bm_id=d['bm_id'])[
                        ['bm_id', 'chem_comp_id', 'chain_id', 'author_residue_number', 'molecule_type']
                    ]
                    for d in dic
                ],
                ignore_index=True
            )
            DF = DF[~DF['chain_id'].str.contains('_')].reset_index(drop=True)

            cifDic = MMCIF2Dict().parse('${complexcif}')['${pdb_id}'.upper()]

            # getting all molecules from cif file and merging with bound molecules
            cif = pd.DataFrame(cifDic['_atom_site'])[['group_PDB', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'auth_asym_id', 'auth_seq_id']].astype({'auth_seq_id': 'int64'}).drop_duplicates()
            cif = cif.query(f"group_PDB == 'HETATM' and label_comp_id != 'HOH' and label_comp_id in {list(DF.chem_comp_id)}")[['label_comp_id', 'label_asym_id', 'label_entity_id', 'auth_asym_id', 'auth_seq_id']].reset_index(drop=True)
            DF = pd.merge(DF, cif.rename(columns={'label_comp_id': 'chem_comp_id', 'auth_asym_id': 'chain_id', 'auth_seq_id': 'author_residue_number'}), how="outer", on=['chem_comp_id', 'author_residue_number', 'chain_id'])

            # fill molecule type for other biological assemblies
            molecule_type = DF[~DF['molecule_type'].isnull()][['chem_comp_id', 'molecule_type']].drop_duplicates().set_index('chem_comp_id')['molecule_type'].to_dict()
            DF['molecule_type'] = DF['chem_comp_id'].apply(lambda x: molecule_type[x])

            # getting biological assembly
            try:
                ba = pd.DataFrame(cifDic['_pdbx_struct_assembly_gen'])[['assembly_id', 'asym_id_list']]
                ba = ba.assign(asym_id_list=ba['asym_id_list'].str.split(',')).explode('asym_id_list').rename(columns={'asym_id_list': 'chain_id'})
            except ValueError:
                ba = pd.Series(cifDic['_pdbx_struct_assembly_gen']).to_frame().T[['assembly_id', 'asym_id_list']]
                ba = ba.assign(asym_id_list=ba['asym_id_list'].str.split(',')).explode('asym_id_list').rename(columns={'asym_id_list': 'chain_id'})

            ba = ba.drop_duplicates(subset=['chain_id']).reset_index(drop=True)
            DF = pd.merge(DF, ba, how="left", on=['chain_id'])

            # identifying ligands
            DF.loc[(DF.molecule_type != 'Carbohydrate-polymer') & (~ DF.chem_comp_id.isin(excluded)), 'molecule_type'] = 'Ligand'
            
            if len(DF[DF['molecule_type'] == 'Ligand']['chem_comp_id'].unique()) > 2:
                try:
                    if type(cifDic['_pdbx_entity_instance_feature']['auth_comp_id']) == str:
                        dic = dict(zip([cifDic['_pdbx_entity_instance_feature']['auth_comp_id']], [cifDic['_pdbx_entity_instance_feature']['feature_type']]))
                        potentialLigands = [x for x in DF[DF['molecule_type'] == 'Ligand']['chem_comp_id'].unique() if x in dic and dic[x] == 'SUBJECT OF INVESTIGATION']
                    else:
                        dic = dict(zip(cifDic['_pdbx_entity_instance_feature']['auth_comp_id'], cifDic['_pdbx_entity_instance_feature']['feature_type']))
                        potentialLigands = [x for x in DF[DF['molecule_type'] == 'Ligand']['chem_comp_id'].unique() if x in dic and dic[x] == 'SUBJECT OF INVESTIGATION']
                    
                    if len(potentialLigands) <= 2:
                        DF['molecule_type'] = 'Bound'
                        DF.loc[DF.chem_comp_id.isin(potentialLigands), 'molecule_type'] = 'Ligand'
                except:
                    pass

            # finding potential covalent link for each ligand
            if '_struct_conn' in cifDic:
                try:
                    covale = pd.DataFrame(cifDic['_struct_conn'])
                    covale = covale[covale['conn_type_id'] == 'covale']
                except ValueError:
                    covale = pd.Series(cifDic['_struct_conn']).to_frame().T
                    covale = covale[covale['conn_type_id'] == 'covale']
                
                if not covale.empty:
                    potentialLinks = ''
                    for lig in DF[DF['molecule_type'] == 'Ligand'].itertuples():
                    
                        ligcovale = covale.query(f"ptnr2_auth_comp_id == '{lig.chem_comp_id}' and ptnr2_auth_asym_id == '{lig.chain_id}' and ptnr2_auth_seq_id == '{lig.author_residue_number}'")
                    
                        if not ligcovale.empty:
                            for cov in ligcovale.itertuples():
                                potentialLinks += f'${complexcif} {lig.chem_comp_id}.cif {cov.ptnr1_label_comp_id} {cov.ptnr1_auth_asym_id} {cov.ptnr1_auth_seq_id} {cov.ptnr1_label_atom_id} {cov.ptnr2_label_comp_id} {cov.ptnr2_auth_asym_id} {cov.ptnr2_label_atom_id}-'.replace('"', '').replace("'", '')
                    print(potentialLinks)
        
            DF.to_csv(f'${pdb_id}_bound_molecules.csv', index = False)
        
        else:
            with open(f'${pdb_id}_bound_molecules.csv', 'w') as f:
                f.write('error,chem_comp_id\\nAPI not found,\\n')
    """
}

// 4. First quality check
process first_quality_check {

    // In python3, using the pdbecif.mmcif_tools package
    // Get the validation report from RCSB PDB
    // Compare the resolution and RFree to the parameters
    // Get ramachandran outliers from the validation CIF

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif), path(boundMolecules)

    output:
        tuple val(pdb_id), path(boundMolecules), emit: ligand_files
        tuple val(pdb_id), stdout, emit: log
        path '*_validation.cif', optional: true

    script:
    """
        #!/usr/bin/python3

        import os, requests, sys
        from pdbecif.mmcif_tools import MMCIF2Dict
        import pandas as pd

        pdb = '${pdb_id}'

        log = "First quality check:\\n                          found | allowed\\n"

        good = True

        try:
            ligand_list = pd.read_csv('${boundMolecules}', dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')

            if 'error' in ligand_list.columns:
                log = "\\nFirst quality check:\\n\\n    No response from PDBe\\n"
                good = False
            else:
                ligand_list = ligand_list.query("molecule_type == 'Ligand'")
                log += f"    Nb ligand(s)              {len(set(ligand_list['chem_comp_id'])):1d} | ${params.maxLigands}\\n"
                if len(set(ligand_list['chem_comp_id'])) not in range(1, int('${params.maxLigands}') + 1):
                    good = False
        except Exception:
            log += f"    Nb ligand(s)              0 | ${params.maxLigands}\\n"
            good = False

        if good:
            url = f'https://ftp.ebi.ac.uk/pub/databases/pdb/validation_reports/{pdb[1:3]}/{pdb}/{pdb}_validation.cif.gz'
            cmd = os.system(f'curl "{url}" | gunzip > {pdb}_validation.cif')

            if os.WEXITSTATUS(cmd) != 0:
                #print('    Cannot find validation CIF.')
                dic = MMCIF2Dict().parse(f'${complexcif}')[pdb.upper()]

                res = float(dic['_refine'].get('ls_d_res_high', None).replace('?', '') or 0)
                rfree = float(dic['_refine'].get('ls_R_factor_R_free', None).replace('?', '') or 0)
                rfactor = float(dic['_refine'].get('ls_R_factor_obs', None).replace('?', '') or 0)
                diffr = rfree - rfactor
                good = False
            else:
                try:
                    dic = MMCIF2Dict().parse(f'{pdb}_validation.cif')[pdb.upper()]
                except KeyError:
                    dic = MMCIF2Dict().parse(f'{pdb}_validation.cif')['BlockName']
                
                # Extraire les valeurs de résolution et R
                res, rfree, rfactor, diffr = None, None, None, None
                if '_pdbx_vrpt_summary_diffraction' in dic:
                    for key in ['PDB_resolution_high', 'EDS_res_high']:
                        res = float(dic['_pdbx_vrpt_summary_diffraction'].get(key, None) or 0)
                        if res:
                            break

                    for key in ['PDB_R', 'DCC_R']:
                        rfactor = float(dic['_pdbx_vrpt_summary_diffraction'].get(key, None) or 0)
                        if rfactor:
                            break
                    for key in ['PDB_R', 'DCC_R']:
                        rfree = float(dic['_pdbx_vrpt_summary_diffraction'].get(f"{key}free", None) or 0)
                        if rfree:
                            break
                    if rfactor and rfree:
                        diffr = rfree - rfactor

                # Si les valeurs ne sont pas trouvées, essayer avec le fichier CIF principal
                if not all([res, rfree, rfactor]):
                    cif = MMCIF2Dict().parse("${complexcif}")[pdb.upper()]
                    if not res: res = float(cif.get('_refine', {}).get('ls_d_res_high', None).replace('?', '') or 0)
                    if not rfree: rfree = float(cif.get('_refine', {}).get('ls_R_factor_R_free', None).replace('?', '').replace('.', '') or 0)
                    if not rfactor: rfactor = float(cif.get('_refine', {}).get('ls_R_factor_obs', None).replace('?', '') or 0)
                    diffr = rfree - rfactor
            
            # Check resolutions
            if res:
                log += f"    Resolution            {res:.3f} | ${params.maxRes}\\n"
                if res > float('${params.maxRes}'):
                    good = False
            if rfree:
                log += f"    Rfree                 {rfree:.3f} | ${params.maxRFree}\\n"
                if rfree > float('${params.maxRFree}'):
                    good = False
            if rfactor:
                log += f"    R-factor              {rfactor:.3f} | ${params.maxR}\\n"
                if rfactor > float('${params.maxR}'):
                    good = False
            if diffr and round(diffr, 2) > 0.05:
                good = False

            if not all([res, rfree, rfactor]):
                log += "\\n    Missing values\\n"
                good = False

            if os.WEXITSTATUS(cmd) == 0 and good:

                DATA = pd.DataFrame()

                columns_mapping = {
                    '_pdbx_vrpt_model_instance': [
                        'label_comp_id', 'auth_asym_id', 'auth_seq_id', 'label_alt_id',
                        'count_mogul_bond_outliers', 'count_mogul_angle_outliers', 'count_mogul_torsion_outliers'
                    ],
                    '_pdbx_vrpt_model_instance_geometry': ['bonds_RMSZ', 'angles_RMSZ'],
                    '_pdbx_vrpt_model_instance_density': ['RSRCC', 'RSR', 'RSRZ']
                }

                for key, columns in columns_mapping.items():
                    try:
                        df_tmp = pd.DataFrame.from_dict(dic[key], orient = 'index').T.set_index('id' if key == '_pdbx_vrpt_model_instance' else 'instance_id')
                        DATA = DATA.join(df_tmp[df_tmp.columns.intersection(columns)], how='outer') if not DATA.empty else df_tmp[df_tmp.columns.intersection(columns)]
                    except KeyError:
                        pass

                try:
                    if '_pdbx_vrpt_model_instance_density' in dic:
                        density_df = pd.DataFrame.from_dict(dic['_pdbx_vrpt_model_instance_density']).set_index('instance_id')
                        valid_density = density_df.query('RSRCC != "?" and RSR != "?"')[['RSRCC', 'RSR']].astype({'RSRCC': 'float64', 'RSR': 'float64'})
                        m = valid_density.mean()

                        log += f"    RSRCC mean            {m['RSRCC']:.3f} | >=0.8\\n"
                        #if m['RSRCC'] < 0.8:
                        #    good = False

                        log += f"    RSR mean              {m['RSR']:.3f} | <=0.3\\n"
                        #if m['RSR'] > 0.3:
                        #    good = False
                except Exception:
                    pass

                try:
                    keys = {
                        'percent_ramachandran_outliers': 'Ramachandran outliers(%)',
                        'percent_rotamer_outliers': 'Rotamer outliers(%)',
                        'clashscore': 'Clashscore',
                        'bonds_RMSZ': 'Bonds RMSZ',
                        'angles_RMSZ': 'Angles RMSZ'
                    }
                    geometry_data = pd.DataFrame(dic['_pdbx_vrpt_summary_geometry'], index=[0])
                    geometry_data = geometry_data.rename(columns=lambda c: keys.get(c, c))
                    geometry_data = geometry_data[geometry_data.columns.intersection(keys.values())]
                    
                    if not geometry_data.empty:
                        log += "\\n    " + geometry_data.to_markdown(index=False, tablefmt='simple', numalign="center", stralign="center").replace("\\n", "\\n    ") + "\\n"

                except Exception:
                    pass
                
                # Afficher les données si elles ne sont pas vides
                if not DATA.empty:
                    keys = {
                        'label_comp_id': 'Ligand', 'auth_asym_id': 'Chain', 'auth_seq_id': 'ID', 'label_alt_id': 'alt loc',
                        'bonds_RMSZ': 'Bonds RMSZ', 'angles_RMSZ': 'Angles RMSZ',
                        'count_mogul_angle_outliers': 'Angle outliers', 'count_mogul_bond_outliers': 'Bond outliers',
                        'count_mogul_torsion_outliers': 'Torsion outliers'
                    }
                    DATA = DATA[DATA.label_comp_id.isin(ligand_list)].rename(columns=lambda c: keys.get(c, c))
                    DATA = DATA.dropna(how='all', subset=[c for c in DATA.columns if c not in ['Ligand', 'Chain', 'ID', 'alt loc']])

                    if not DATA.empty:
                        log += "\\n\\n    " + DATA.to_markdown(index=False, tablefmt='simple', numalign="center", stralign="center").replace("\\n", "\\n    ") + "\\n"

        if good:
            log += "\\nFirst quality check is OK"
            print(log)
        else:
            log += "\\nFirst quality check is not OK"
            print(log)
    """
}

// 5. Write ligand files
process create_ligand_file {

    // In Bash
    // Create the ligand PDB file from the complex PDB file (if exists)
    // Retrieve the ligand mmCIF file

    label 'withdocker'
    tag "${pdb_id}"

    errorStrategy { task.attempt == 3 ? 'retry' : 'ignore' }
    maxRetries 3
 
    input:
        tuple val(pdb_id), path(complexpdb), path(boundMolecules)
    
    output:
        tuple val(pdb_id), path('*.cif'), emit: ligandcif_files
        tuple val(pdb_id), path('*.pdb'), optional: true
        tuple val(pdb_id), stdout, emit: log

    
    script:
    """
        printf "Get ligand files and reactions:\n"
        
        awk 'NR > 1 { print }' ${boundMolecules} | grep 'Ligand' | while read line
        do

            lig=`echo \$line | awk -F"," '{ print \$2 }'`

            if [ -s ${complexpdb} ] && [ "\${#lig}" -lt 4 ];
            then
                chain=`echo \$line | awk -F"," '{ print \$3 }'`
                number=`echo \$line | awk -F"," '{ print \$4 }'`
                printf -v s "%3s%2s%4s" "\$lig" "\$chain" "\$number"

                if grep '^HETATM' ${complexpdb} | grep -q "\${s}";
                then
                    grep '^HETATM' ${complexpdb} | grep "\${s}" > \${lig}_\${chain}_\${number}.pdb
                fi
            fi
            
            if [ ! -f \$lig.cif ];
            then
                res=\$(curl -f -s -m 30 --write-out "%{http_code}" "https://ftp.ebi.ac.uk/pub/databases/msd/pdbechem_v2/ccd/\${lig:0:1}/\$lig/\$lig.cif" --output \${lig}.cif)
                
                if [[ \$res != 200 ]]
                then
                    touch \${lig}.cif
                fi
                
                if [ -s \$lig.cif ];
                then
                    if grep -q "Not Found" \${lig}.cif
                    then
                        printf "\n    \$lig CIF file not found."
                    else
                        printf "\n    \$lig CIF file found."
                    fi
                else
                    printf "\n    \$lig CIF file empty."
                fi
            fi
        done
    """
}

// 6. Identify reaction if covalent
process identify_reaction {
	
    // In Bash, using the the identify_reaction.prl scipt
    // Run the script
    // Identify the ligand covalent bond (if exists)

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif), path(ligandcif), val(potentialLink)

    output:
        path('*_covalent_reaction.dat')
        tuple val(pdb_id), path(complexcif), path(ligandcif), env('LINKS'), emit: covalentLinks
        tuple val(pdb_id), stdout, emit: log


    script:
    """
        touch covalent_reaction.dat
        x=''

        potentialLink='${potentialLink}'
        IFS='-'
        read -ra links <<< "\$potentialLink"
        
        # Loop over each link
        for link in "\${links[@]}";
        do
            x+=`/app/utils/identify_reaction.prl \$link`
        done

        tmp=\${x//-/"\\n    "}
        printf "\n    \$tmp"
        
        # export the covalent links
        export LINKS="links:\$x"

        mv covalent_reaction.dat ${pdb_id}_covalent_reaction.dat
    """
}

// 7. Ligand quality check
process ligand_quality_check {

    // In python3, using the pdbecif.mmcif_tools package
    // For each ligand, check if heavy atoms are missing compared to the model cif file
    // Check the occupancy of the ligand

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif), path(ligandcif), val(covalentLinks), path(boundMolecules)

    output:
        tuple val(pdb_id), path(complexcif), path(boundMolecules), stdout, emit: ligandQuality


    script:
    """
        #!/usr/bin/python3

        import sys
        import pandas as pd
        from pdbecif.mmcif_tools import MMCIF2Dict

        print('Ligand quality check:\\n')
        covalentLinks = '${covalentLinks}'
        
        ligands = pd.read_csv('${boundMolecules}', dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
        ligands = ligands.query("molecule_type == 'Ligand'").reset_index(drop=True)
        cifDic = MMCIF2Dict().parse('${complexcif}')['${pdb_id}'.upper()]
        cif = pd.DataFrame(cifDic['_atom_site']).astype({'occupancy': float})[['group_PDB', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'label_comp_id', 'label_asym_id', 'label_seq_id', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'type_symbol']]
        cif = cif[cif['group_PDB'] == 'HETATM']

        good = []

        # for each ligand must get atom sites from structure cif and compare the number of atoms (without H) to the ligand cif
        for lig in ligands.itertuples():
            ligcif = cif.query(f"auth_comp_id == '{lig.chem_comp_id}' and auth_asym_id == '{lig.chain_id}' and auth_seq_id == '{lig.author_residue_number}' and type_symbol != 'H'").drop_duplicates(subset=['auth_comp_id', 'auth_asym_id', 'auth_atom_id'])
            modelcif = pd.DataFrame(MMCIF2Dict().parse(f'{lig.chem_comp_id}.cif')[lig.chem_comp_id]['_chem_comp_atom'])[['comp_id', 'atom_id', 'type_symbol', 'model_Cartn_x', 'model_Cartn_y', 'model_Cartn_z', 'pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal', 'pdbx_model_Cartn_z_ideal', 'pdbx_component_atom_id', 'pdbx_component_comp_id', 'pdbx_ordinal']]
            modelcif = modelcif.query("type_symbol != 'H'")
            
            # check occupancy
            if len(ligcif['occupancy'].unique()) == 1:
                print(f'    Occupancy of {lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number} is {ligcif['occupancy'].unique()[0]*100}%.')
                if ligcif['occupancy'].unique()[0] >= ${params.occupancy}:
                    
                    # check missing atoms
                    if ligcif.shape[0] != modelcif.shape[0]:

                        if f'Reaction found for {lig.chem_comp_id}' in covalentLinks:
                            good.append(f'{lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number}')
                            print(f'    Quality of ligand {lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number} looks good.')
                        else:
                            print(f'    Missing atoms for {lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number}.')
                    else:
                        good.append(f'{lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number}')
                        print(f'    Quality of ligand {lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number} looks good.')
            else:
                print(f'    Multiple occupancies for {lig.chem_comp_id} {lig.chain_id} {lig.author_residue_number} equal to {"-".join([f"{o * 100}%" for o in ligcif['occupancy'].unique()])}.')

        if ligands.shape[0] > 1 and good:
            print(f'\\nLigand quality check is OK.\\nConsider using {" or ".join(good)}')
        elif good:
            print('\\nLigand quality check is OK.')
        else:
            print('\\nLigand quality check is not OK.')
    """
}

// 8. Second quality check
process second_quality_check {

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    // In python3
    // Calculates the number of crystal contacts for each ligand using gemmi

    input:
        tuple val(pdb_id), path(complexcif), path(boundMolecules), val(ligandQuality)

    output:
        tuple val(pdb_id), path(complexcif), emit: files
        tuple val(pdb_id), path(boundMolecules), stdout, emit: secondQuality


    script:
    """
    #!/usr/bin/python3

    import gemmi, re
    import pandas as pd

    print("Second quality check:\\n")

    ligandQuality = '''${ligandQuality.replace('\n', '-')}'''.replace('-', '\\n')

    try:
        st = gemmi.read_structure('${complexcif}')
        st.remove_waters()
        cs = gemmi.ContactSearch(4.5)
        ns = gemmi.NeighborSearch(st[0], st.cell, 5).populate(include_h=False)
        results = cs.find_contacts(ns)
        ligands_df = pd.read_csv('${boundMolecules}', dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
        ligands_df = ligands_df[ligands_df['molecule_type'] == 'Ligand']
        cc_dict = {}
        for _, row in ligands_df.iterrows():
            cc_dict[f"{row['chem_comp_id']} {row['chain_id']} {row['author_residue_number']}"] = set()

        unique_ligands = ligands_df['chem_comp_id'].unique()

        for res in results:
            # keep only contacts involving a ligand and different asymmetric units
            if res.image_idx != 0:
                # keep only contacts involving a ligand
                if any(lig == res.partner1.residue.name for lig in unique_ligands): 
                    cc_dict[f'{res.partner1.residue.name} {res.partner1.chain.name} {res.partner1.residue.seqid.num}'].add(f'{res.partner2.residue.name} {res.partner2.chain.name} {res.partner2.residue.seqid.num}')
                elif any(lig == res.partner2.residue.name for lig in unique_ligands):
                    cc_dict[f'{res.partner2.residue.name} {res.partner2.chain.name} {res.partner2.residue.seqid.num}'].add(f'{res.partner1.residue.name} {res.partner1.chain.name} {res.partner1.residue.seqid.num}')

        good = []
        overall_good = []
        for lig, contacts in cc_dict.items():
            print(f"    Found {len(contacts)} crystal contacts for {lig}")
            if len(contacts) == 0:
                good.append(lig)
                if f'Quality of ligand {lig} looks good.' in ligandQuality:
                    overall_good.append(lig)

        if len(good) > 0:
            if len(overall_good) > 0:
                print(f"\\nSecond quality check is OK.")
                if len(overall_good) < ligands_df.shape[0]:
                    print(f"Consider using {' or '.join(overall_good)}")
                else:
                    if 'Consider using' in ligandQuality:
                        print(re.search('Consider using.*\\n', ligandQuality).group().strip())
            else:
                print("\\nSecond quality check is not OK.")
        else:
            print("\\nSecond quality check is not OK.")
    except Exception as e:
        print("    Not able to calculate crystal contacts")
        print("\\nSecond quality check is not OK.")
    """
}

// 9. Calculate EDIA
process calculate_EDIAm {

    // In Bash, using gemmi and density-fitness
    // Get the density coefficients from RCSB
    // Convert coefficients to CCP4 map files using gemmi
    // Get the density map using density-fitness

    label 'withdocker'
    // label 'slurm_job'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif)

    output:
        tuple val(pdb_id), path(complexcif), path('*_density_fitness.dat'), emit: calculateEDIA
        tuple val(pdb_id), stdout, emit: log


    script:
    """ 
    echo "Third quality check:\n"
    
    pdb="${pdb_id}"
    url="https://files.rcsb.org/pub/pdb/validation_reports"

    vdir=\$url/\${pdb:1:2}/\${pdb}

    if wget -q "\$vdir/\${pdb}_validation_2fo-fc_map_coef.cif.gz"
    then
        gunzip \${pdb}_validation_2fo-fc_map_coef.cif.gz

        if wget -q "\$vdir/\${pdb}_validation_fo-fc_map_coef.cif.gz"
        then
            gunzip \${pdb}_validation_fo-fc_map_coef.cif.gz

            if [ -s \${pdb}_validation_2fo-fc_map_coef.cif ] && [ -s \${pdb}_validation_fo-fc_map_coef.cif ];
            then
                gemmi sf2map \${pdb}_validation_2fo-fc_map_coef.cif 2fo.map
                gemmi sf2map -d \${pdb}_validation_fo-fc_map_coef.cif fo.map

                if grep -q '^_reflns.d_resolution_low' ${complexcif};
                then
                    reslo=`grep '^_reflns.d_resolution_low' ${complexcif} | awk '{print \$2}'`
                    reshi=`grep '^_reflns.d_resolution_high' ${complexcif} | awk '{print \$2}'`

                    if ! [[ \$reslo =~ ^[0-9]+\$ ]] || ! [[ \$reshi =~ ^[0-9]+\$ ]];
                    then
                        reslo=`grep '^_refine.ls_d_res_low' ${complexcif} | awk '{print \$2}'`
                        reshi=`grep '^_refine.ls_d_res_high' ${complexcif} | awk '{print \$2}'`
                    fi
                else
                    reslo=`grep '^_refine.ls_d_res_low' ${complexcif} | awk '{print \$2}'`
                    reshi=`grep '^_refine.ls_d_res_high' ${complexcif} | awk '{print \$2}'`
                fi

                res=`density-fitness --verbose --compounds /app/utils/components.cif --fomap fo.map --dfmap 2fo.map --reslo \$reslo --reshi \$reshi --xyzin ${complexcif} --output-format edstats -o \${pdb}_density_fitness.dat || true | touch \${pdb}_density_fitness.dat`

                if [ -s \${pdb}_density_fitness.dat ];
                then
                    echo "    Density map file retrieved."
                else
                    echo "    Unable to calculate density map."
                    echo "\nThird quality check is not OK."
                fi
            else
                echo "    Density map file(s) empty."
                echo "\nThird quality check is not OK."
            fi;
        fi 
    else
        touch \${pdb}_density_fitness.dat
        echo "    No density map file retrieved."
        echo "\nThird quality check is not OK."
    fi    
    """
}

// 10. Third quality check
process third_quality_check {
    
    // In python3
    // Get residues close to the ligand (within 5A and within 7.5A)
    // Check EDIAm score for ligands and close residues

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(complexcif), path(densityFitness), path(boundMolecules), val(secondQuality)

    output:
        path '*_edia.log', optional: true
        tuple val(pdb_id), path('*_close_residues.csv'), emit: closeResidues, optional: true
        tuple val(pdb_id), stdout, emit: log

    script:
    """
    #!/usr/bin/python3

    import sys
    import pandas as pd
    import numpy as np
    from pdbecif.mmcif_tools import MMCIF2Dict

    # Read density data
    EDIA_df = pd.read_csv('${densityFitness}', sep='\\t', usecols = ['RESIDUE', 'EDIAm']).rename(columns = {'RESIDUE': 'key'})

    filter_ligand = ${params.filter_ligand}
    filter_5A = ${params.filter_5A}
    filter_7A = ${params.filter_7A}

    if not EDIA_df.empty:

        EDIA_df[['label_comp_id', 'label_asym_id', 'label_seq_id']] = EDIA_df['key'].str.split(pat = '_', expand=True)
        EDIA_df.sort_values(by='EDIAm', ascending=False, inplace = True)
        EDIA_df.drop_duplicates(subset=['key'], inplace=True)
        EDIA_df.sort_index(inplace=True)

        # Check ligand resolution
        ligandFailure = False
        log = 'Checking ligands:\\n'
        ligandSuccess = False

        # Read ligand list
        ligands = pd.read_csv('${boundMolecules}', dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
        ligands = ligands.query("molecule_type == 'Ligand'").reset_index(drop=True)
            
        # update with EDIA data
        ligands = ligands.merge(EDIA_df[EDIA_df['label_comp_id'].isin(ligands['chem_comp_id'])])
        ligands['result'] = ligands['EDIAm'].apply(lambda x: 'Success' if x >= filter_ligand else 'Failure')
        
        goodLigand = ligands[ligands['result'] == 'Success'].apply(
            lambda row: [row['label_comp_id'], str(row['chain_id']), str(row['author_residue_number'])],
            axis=1
        ).tolist()

        if 'Success' in ligands['result'].values: ligandSuccess = True
        if 'Failure' in ligands['result'].values: ligandFailure = True

        sfmt = '    {chem_comp_id}_{chain_id}_{author_residue_number} = {EDIAm} : {result}'.format
        log += '\\n'.join(ligands.apply(lambda x: sfmt(**x), axis = 1)) + '\\n'

        if ligandFailure:
            if ligandSuccess:
                ligandFailure = False
            else:    
                print('    Failure due to bad electron density support for a ligand.')
                print("\\nThird quality check is not OK.")

        if not ligandFailure:

            cifDic = MMCIF2Dict().parse('${complexcif}')['${pdb_id}'.upper()]['_atom_site']
            cif = pd.DataFrame(cifDic)[['group_PDB', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'label_comp_id', 'label_asym_id', 'label_seq_id', 'label_alt_id', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id']]
            
            # Proteins coordinates
            #atom_cif = cif.query("group_PDB == 'ATOM' and label_alt_id in ['.', 'A']").reset_index(drop=True)
            atom_cif = cif.query("label_alt_id in ['.', 'A'] and label_comp_id != 'HOH'").reset_index(drop=True)
            atom_coords = atom_cif[['Cartn_x', 'Cartn_y', 'Cartn_z']].astype(float).to_numpy()

            # Ligands coordinates
            lig_cif = cif[cif['auth_comp_id'].isin(set(ligands['chem_comp_id']))].query("group_PDB == 'HETATM'").reset_index(drop=True)
            lig_coords = lig_cif[['Cartn_x', 'Cartn_y', 'Cartn_z']].astype(float).to_numpy()

            # Calculate distances
            distances = np.linalg.norm(atom_coords[:, None, :] - lig_coords[None, :, :], axis=2)
            close_residues = np.where(distances <= 7.5)

            log += '\\nChecking protein residues for the interaction:\\n'

            # Récupérer les indices des résidus proches
            atom_rows = atom_cif.iloc[close_residues[0]].reset_index(drop=True)
            lig_rows = lig_cif.iloc[close_residues[1]].reset_index(drop=True)

            # Fusionner les données des atomes et des ligands
            merged = pd.concat([atom_rows, lig_rows.add_suffix('_lig')], axis=1)
            merged.loc[merged.label_seq_id == '.', 'label_seq_id'] = '0'
            merged.loc[merged.label_seq_id_lig == '.', 'label_seq_id_lig'] = '0'
            merged['key'] = merged['label_comp_id'] + '_' + merged['label_asym_id'] + '_' + merged['label_seq_id']
            merged['key_lig'] = merged['label_comp_id_lig'] + '_' + merged['label_asym_id_lig'] + '_' + merged['label_seq_id_lig']
            merged = merged.merge(EDIA_df[['key', 'EDIAm']], on='key', how='left')

            # Identify residues at 5.0 Å or less
            residues_at_5A = merged[distances[close_residues] <= 5.0].copy()
            residues_at_5A = residues_at_5A.query("key != key_lig")
            residues_at_5A.drop_duplicates(subset=['auth_seq_id_lig', 'auth_comp_id_lig', 'auth_asym_id_lig', 'key', 'EDIAm'], inplace=True)
            residues_at_5A['log'] = residues_at_5A.apply(
                lambda row: f"    Residue {row['auth_comp_id']}:{row['label_asym_id']}:{row['label_seq_id']} ({row['auth_seq_id']}.{row['auth_asym_id']}) with EDIAm = {row['EDIAm']:.3f} is at less than 5.0 A from {row['auth_comp_id_lig']}:{row['auth_asym_id_lig']}:{row['auth_seq_id_lig']}\\n",
                axis=1
            )

            # Identify residues at between 5.0 Å and 7.5 Å
            residues_at_7A = merged[(distances[close_residues] > 5.0) & (distances[close_residues] <= 7.5)].copy()
            residues_at_7A = residues_at_7A.query("key != key_lig")
            residues_at_7A.drop_duplicates(subset=['auth_seq_id_lig', 'auth_comp_id_lig', 'auth_asym_id_lig', 'key', 'EDIAm'], inplace=True)
            residues_at_7A['log'] = residues_at_7A.apply(
                lambda row: f"    Residue {row['auth_comp_id']}:{row['label_asym_id']}:{row['label_seq_id']} ({row['auth_seq_id']}.{row['auth_asym_id']}) with EDIAm = {row['EDIAm']:.3f} is at less than 7.5 A from {row['auth_comp_id_lig']}:{row['auth_asym_id_lig']}:{row['auth_seq_id_lig']}\\n",
                axis=1
            )

            # Update log
            log += ''.join(residues_at_5A['log'].tolist())
            log += ''.join(residues_at_7A['log'].tolist())

            # Check quality
            proteinFailure = (
                (residues_at_5A['EDIAm'] < filter_5A).any() or
                (residues_at_7A['EDIAm'] < filter_7A).any()
            )

            # Get bad ligands looking at residues at 5.0 Å or less and 7.5 Å
            badLigand = residues_at_5A[residues_at_5A['EDIAm'] < filter_5A].drop_duplicates(subset = ['auth_comp_id_lig', 'auth_seq_id_lig', 'auth_asym_id_lig']).apply(
                    lambda row: [row['auth_comp_id_lig'], row['auth_asym_id_lig'], row['auth_seq_id_lig']],
                    axis=1
                ).tolist() + residues_at_7A[residues_at_7A['EDIAm'] < filter_7A].drop_duplicates(subset = ['auth_comp_id_lig', 'auth_seq_id_lig', 'auth_asym_id_lig']).apply(
                    lambda row: [row['auth_comp_id_lig'], row['auth_asym_id_lig'], row['auth_seq_id_lig']],
                    axis=1
                ).tolist()
            
            residues_at_5A['distance'] = 5
            residues_at_7A['distance'] = 7.5
            pd.concat([residues_at_5A, residues_at_7A]).drop_duplicates(['key', 'key_lig'])[['auth_comp_id_lig', 'auth_asym_id_lig', 'auth_seq_id_lig', 'auth_comp_id', 'auth_asym_id', 'auth_seq_id', 'distance']].to_csv('${pdb_id}_close_residues.csv', index = False, sep = ',', header = True)
            
            with open('${pdb_id}_edia.log', 'w') as OUT:
                OUT.write(log)

            qc_second = '''${secondQuality.replace('\n', '-')}'''.replace('-', '\\n')

            if proteinFailure:
                if ligandSuccess:
                    goodEDIA = []
                    for lig in goodLigand:
                        if lig not in badLigand:
                            goodEDIA.append(' '.join(lig))
                            proteinFailure = False
                            
                    if goodEDIA:
                        print('    EDIA looks good for ' + ' and '.join(goodEDIA) + '.')

                    if not proteinFailure:
                        if 'Consider using ' in qc_second:
                            cc = qc_second[qc_second.index('Consider using '):].replace('Consider using ', '').strip().split(' or ')
                            good = [lig for lig in goodEDIA if lig in cc]
                            
                            if good:
                                print("\\nThird quality check is OK.")
                                print('\\nBest ligands: ' + ' and '.join(good))
                            else:
                                print("    Looking at EDIA and crystal contacts, overall quality not good.")
                                print("\\nThird quality check is not OK.")
                        else:
                            print("\\nThird quality check is OK.")
                            print('\\nBest ligands: ' + ' and '.join(goodEDIA))
                    else:
                        print("    Failure due to bad electron density support for a residue in the vicinity of a ligand.")
                        print("\\nThird quality check is not OK.") 
                else:
                    print("    Failure due to bad electron density support for a residue in the vicinity of a ligand.")
                    print("\\nThird quality check is not OK.")
            elif not ligandFailure and not proteinFailure:
                print("    EDIA looks good.")
                print("\\nThird quality check is OK.")

                if 'Consider using' in qc_second:
                    print('\\n' + qc_second[qc_second.index('Consider using '):].replace('Consider using', 'Best ligands:').replace('or', 'and').strip())
                else:
                    print('\\nBest ligands: ' + ' and '.join(' '.join(lig) for lig in goodLigand))
    
        with open('${pdb_id}_edia.log', 'w') as OUT:
            OUT.write(log)      
    else:
        print("    Density file is empty.\\nThird quality check is not OK.")

    """
}

// 11. Get mutations and PTM
process get_mutations_ptm {

    // In python3, using the PDBe API
    // Get the number of mutations and PTM in the complex
    // Cross-check with residues close to the ligand

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(closeResidues)

    output:
        path '*_mutations.csv', optional: true
        path '*_ptm.csv', optional: true
        path '*_modified.csv', optional: true
        tuple val(pdb_id), stdout, emit: log


    script:
    """
        #!/usr/bin/python3

        import requests
        import pandas as pd

        close_residues = pd.read_csv('${closeResidues}', dtype = {'auth_comp_id_lig':str})
        close_residues['key'] = close_residues['auth_asym_id'].astype(str) + '_' + close_residues['auth_seq_id'].astype(str)

        response = requests.get(f"https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/mutated_AA_or_NA/${pdb_id}")

        nMutations = 0
        if response.status_code == 200:
            dic = response.json()['${pdb_id}']

            listofdic = []
            for entry in dic:
                listofdic.append({'chain_id': entry['chain_id'],
                                'author_residue_number': entry['author_residue_number'],
                                'chem_comp_id': entry['chem_comp_id'],
                                'to': entry['mutation_details']['to'],
                                'from': entry['mutation_details']['from'],
                                'type': entry['mutation_details']['type']})
                
            df = pd.DataFrame.from_dict(listofdic).drop_duplicates().sort_values(by=['chain_id', 'author_residue_number'])
            df['author_residue_number'] = df['author_residue_number'].astype("Int64")
            df['key'] = df['chain_id'].astype(str) + '_' + df['author_residue_number'].astype(str)
            merged = pd.merge(df, close_residues, how='left', on='key')
            merged['close_to'] = merged['auth_comp_id_lig'] + '_' + merged['auth_asym_id_lig'] + '_' + merged['auth_seq_id_lig'].astype("Int64").astype(str)
            merged = merged[['chain_id', 'author_residue_number', 'chem_comp_id', 'to', 'from', 'type', 'close_to']]
            
            nMutations = merged.shape[0]

            if nMutations > 0:
                merged.to_csv('${pdb_id}_mutations.csv', index = False)

        response = requests.get('https://www.ebi.ac.uk/pdbe/api/v2/pdb/entry/modified_AA_or_NA/${pdb_id}')

        nPTM = 0
        if response.status_code == 200:
            df = pd.DataFrame(response.json()['${pdb_id}'])
            df['author_residue_number'] = df['author_residue_number'].astype("Int64")
            df['key'] = df['chain_id'].astype(str) + '_' + df['author_residue_number'].astype(str)
            merged = pd.merge(df, close_residues, how='left', on='key')
            merged['close_to'] = merged['auth_comp_id_lig'] + '_' + merged['auth_asym_id_lig'] + '_' + merged['auth_seq_id_lig'].astype("Int64").astype(str)
            merged = merged[['chain_id', 'author_residue_number', 'chem_comp_id', 'close_to']]

            nPTM = merged.shape[0] 
            
            if nPTM > 0:
                merged.to_csv('${pdb_id}_ptm.csv', index = False)
             
        print('Mutations and Post Translational Modifications (PTM):\\n')
        print('                        found')
        print(f'    Mutations             {nMutations:>3d}')
        print(f'    PTM                   {nPTM:>3d}')
    """
}

// 12. Get binding affinity values
process get_bioactivity {

    // In Bash, using the bioactivity_report_full.tsv from PDBe
    // Get the binding affinity of the complex

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(ligandcif), path(uniprotIDs)

    output:
        path '*_bioactivity.tsv', optional: true
        tuple val(pdb_id), stdout, emit: log


    script:
    """
        #!/usr/bin/python3

        import os
        import pandas as pd
        
        command = f'head -1 /app/utils/bioactivity_report_full.tsv; grep ^${pdb_id} /app/utils/bioactivity_report_full.tsv'
        response = os.popen(command).readlines()

        tmp = [ r.strip().split('\\t') for r in response ]
        df = pd.DataFrame(tmp[1:], columns=tmp[0])
        df = df.query("STANDARD_TYPE in ['IC50', 'Ki', 'Kd'] and not PCHEMBL_VALUE.isnull() and (DATA_VALIDITY_COMMENT == 'Manually validated' or DATA_VALIDITY_COMMENT == '' or DATA_VALIDITY_COMMENT.isnull())")[['PDB', 'CHAIN', 'UNIPROT', 'LIG', 'BMID', 'INCHIKEY', 'CHEMBL_ID_MOL', 'CHEMBL_ID_TAR', 'TARGET_TYPE', 'PCHEMBL_VALUE', 'DESCRIPTION', 'STANDARD_VALUE', 'STANDARD_UNITS', 'STANDARD_TYPE', 'PUBMED_ID', 'DOI', 'URL']]
        
        if df.shape[0] > 0:
            df.to_csv(f'${pdb_id}_bioactivity.tsv', sep = '\\t', index = False)
            print("    Affinity found.")
        else:
            print("    Affinity not found.")

    """
}

// 13. Retrieve ProToss
process retrieve_PROTOSS_files {

    // In python3, using ProToss API
    // Get ProToss files fo the complex

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'
    
    input:
        val(pdb_id)

    output:
        path '*_PROTOSS.*', optional: true
        tuple val(pdb_id), path('*_protein_PROTOSS.pdb'), path('*_ligand_PROTOSS.sdf'), optional: true, emit: protossComplex // JOAQUIN addition
        tuple val(pdb_id), stdout, emit: log
    

    script:
    """
        #!/usr/bin/python3

        from time import sleep
        import requests, urllib

        headers = {
            'Accept':'application/json',
            'Content-Type':'application/json',
        }

        data = '{"protoss":{"pdbCode":"${pdb_id}"}}'

        job = requests.post('https://proteins.plus/api/protoss_rest', headers=headers, data=data)
        x=job.json()

        # 200 = job already exists (cached), 202 = job accepted, still queued/running.
        # Both mean "poll x['location']"; anything else is a real submission error.
        # The previous version only handled 200 here, so a fresh (uncached) PDB ID
        # -- the normal case -- fell straight into the "not available" branch below
        # without ever being polled.
        if x['status_code'] in (200, 202):

            y = {}
            for z in range(0, 30):   # up to 30 x 5s = 150s for the job to finish
                response = requests.get(x['location'])
                y = response.json()
                if y.get('status_code') == 200 and 'protein' in y:
                    break
                if y.get('status_code') not in (200, 202):
                    # a real failure (e.g. "Job loading error"), not "still
                    # processing" -- stop polling instead of burning the
                    # whole retry budget on something that will never
                    # resolve to 200.
                    break
                sleep(5)

            try:
                urllib.request.urlretrieve(y['protein'],"${pdb_id}_protein_PROTOSS.pdb")
                urllib.request.urlretrieve(y['ligands'],"${pdb_id}_ligand_PROTOSS.sdf")
                urllib.request.urlretrieve(y['log'],"${pdb_id}_log_PROTOSS.txt")

                print("    ProToss files retrieved.")
            except KeyError:
                print(f"    ProToss job did not complete in time or failed on the server: {y}.")
        else:
            print("    ProToss files not available on the server.")

    """
}

// 14. Run SIENA (ProteinsPlus API): find related binding-site ensembles
process run_siena {

    // In python3, using the ProteinsPlus SIENA REST API
    // (https://proteins.plus/help/siena_rest)
    // One SIENA job per real ligand found by identify_ligands.

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(boundMolecules)

    output:
        path '*_SIENA_*.csv', optional: true
        tuple val(pdb_id), stdout, emit: log

    script:
    """
        #!/usr/bin/python3

        from time import sleep
        import requests, urllib
        import pandas as pd

        df = pd.read_csv("${boundMolecules}", dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
        ligands = df[df['molecule_type'] == 'Ligand'][['chem_comp_id', 'chain_id', 'author_residue_number']].drop_duplicates()

        if ligands.empty:
            print("    No ligand found for SIENA.")
        else:
            headers = {'Accept': 'application/json', 'Content-Type': 'application/json'}
            for _, lig in ligands.iterrows():
                ligand_str = f"{lig.chem_comp_id}_{lig.chain_id}_{int(lig.author_residue_number)}"
                data = '{"siena":{"pdbCode":"${pdb_id}","pocket":"","ligand":"%s","mode":"screening"}}' % ligand_str

                job = requests.post('https://proteins.plus/api/siena_rest', headers=headers, data=data)
                x = job.json()

                if x.get('status_code') in (200, 202) and 'location' in x:
                    y = {}
                    for z in range(0, 30):
                        response = requests.get(x['location'])
                        y = response.json()
                        if y.get('status_code') == 200 and 'result_table' in y:
                            break
                        if y.get('status_code') not in (200, 202):
                            break   # real failure (e.g. "Job loading error"), stop polling
                        sleep(5)

                    try:
                        urllib.request.urlretrieve(y['result_table'], f"${pdb_id}_SIENA_{ligand_str}.csv")
                        print(f"    SIENA ensemble retrieved for {ligand_str}.")
                    except KeyError:
                        print(f"    SIENA job for {ligand_str} did not complete in time or failed: {y}.")
                else:
                    print(f"    SIENA job for {ligand_str} could not be submitted: {x}.")
        """
}

// 15. Run PoseEdit (ProteinsPlus API): protein-ligand interaction diagram
process run_poseedit {

    // In python3, using the ProteinsPlus PoseEdit REST API
    // (https://proteins.plus/help/poseview2_rest)
    // One PoseEdit job per real ligand found by identify_ligands.

    label 'withdocker'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(boundMolecules)

    output:
        path '*_POSEEDIT_*.svg', optional: true
        tuple val(pdb_id), stdout, emit: log

    script:
    """
        #!/usr/bin/python3

        from time import sleep
        import requests, urllib
        import pandas as pd

        df = pd.read_csv("${boundMolecules}", dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
        ligands = df[df['molecule_type'] == 'Ligand'][['chem_comp_id', 'chain_id', 'author_residue_number']].drop_duplicates()

        if ligands.empty:
            print("    No ligand found for PoseEdit.")
        else:
            headers = {'Accept': 'application/json', 'Content-Type': 'application/json'}
            for _, lig in ligands.iterrows():
                ligand_str = f"{lig.chem_comp_id}_{lig.chain_id}_{int(lig.author_residue_number)}"
                data = '{"poseview2":{"pdbCode":"${pdb_id}","ligand":"%s"}}' % ligand_str

                job = requests.post('https://proteins.plus/api/poseview2_rest', headers=headers, data=data)
                x = job.json()

                if x.get('status_code') in (200, 202) and 'location' in x:
                    y = {}
                    for z in range(0, 30):
                        response = requests.get(x['location'])
                        y = response.json()
                        if y.get('status_code') == 200 and 'result_svg' in y:
                            break
                        if y.get('status_code') not in (200, 202):
                            break   # real failure, stop polling
                        sleep(5)

                    try:
                        urllib.request.urlretrieve(y['result_svg'], f"${pdb_id}_POSEEDIT_{ligand_str}.svg")
                        print(f"    PoseEdit diagram retrieved for {ligand_str}.")
                    except KeyError:
                        print(f"    PoseEdit job for {ligand_str} did not complete in time or failed: {y}.")
                else:
                    print(f"    PoseEdit job for {ligand_str} could not be submitted: {x}.")
        """
}

// 16. Get PDB REDO files
process retrieve_PDBREDO_files {

    // In Bash
    // Get the PDB-redo mmCIF and PDB files of the complex

    label 'withdocker'
    tag "${pdb_id}"

    input:
        val(pdb_id)
    
    output:
        path '*_pdb-redo.*', optional: true
        tuple val(pdb_id), stdout, emit: log

    script:
    """
        touch ${pdb_id}_pdb-redo.cif
        curl -m 30 "https://pdb-redo.eu/db/${pdb_id}/${pdb_id}_final.cif" --output ${pdb_id}_pdb-redo.cif

        if grep -q -i "Not Found" ${pdb_id}_pdb-redo.cif;
        then
            echo "    mmCIF-redo file not found."
        else
            if [ -s ${pdb_id}_pdb-redo.cif ];
            then
                curl "https://pdb-redo.eu/db/${pdb_id}/${pdb_id}_final.pdb" --output ${pdb_id}_pdb-redo.pdb

                if grep -q -i "Not Found" ${pdb_id}_pdb-redo.pdb;
                then
                    echo "    PDB-redo file not found. mmCIF-redo file found."
                else
                    if [ -s ${pdb_id}_pdb-redo.pdb ];
                    then
                        echo "    PDB-redo file found. mmCIF-redo file found."
                    else
                        echo "    PDB-redo file empty."
                    fi
                fi
            else
                echo "    mmCIF-redo file empty."
            fi
        fi

    """
}

// 17. Get ligand pose similarity
process ligand_poses_similarity {

    // In python3
    // Get the similarity between ligand poses

    label 'withdocker'
    tag "${pdb_id}"

    input:
        tuple val(pdb_id), path(boundMolecules), path(closeResidues)
    
    output:
        path '*_ligands_similarity.csv', optional: true

    script:
    """
    
    #!/usr/bin/python3

    import pandas as pd
    import numpy as np

    def get_similarity(lig):
        # Comparer avec les residues_at_5A
        close_residues = pd.read_csv('${closeResidues}', na_filter = False, dtype = {'auth_comp_id_lig': str, 'auth_seq_id_lig': str, 'auth_seq_id': str})
        residues_at_5A = close_residues.query(f'auth_comp_id_lig == "{lig}" and distance == 5').reset_index(drop = True)
        residues_at_5A['key'] = residues_at_5A['auth_comp_id_lig'] + '_' + residues_at_5A['auth_asym_id_lig'] + '_' + residues_at_5A['auth_seq_id_lig']
        residues_at_5A['Binding site residues'] = residues_at_5A['auth_comp_id'] + residues_at_5A['auth_seq_id']
        residues_at_5A['Binding site residues'] = residues_at_5A.groupby('key')['Binding site residues'].transform(' '.join).apply(lambda x: x.split(' '))
        residues_at_5A.drop_duplicates(subset = ['key'], inplace = True)

        if residues_at_5A.shape[0] == 1:
            return pd.DataFrame()

        similarity_data = []
        done = []
        labels = residues_at_5A['key']
        # Initialize similarity matrix
        similarity_matrix = pd.DataFrame(
            np.eye(len(labels)),
            index=labels,
            columns=labels
        )
        for i, row in residues_at_5A.iterrows():
            for j, row2 in residues_at_5A.iterrows():
                if row['key'] != row2['key'] and sorted([row['key'], row2['key']]) not in done:
                    common = set(row['Binding site residues']).intersection(set(row2['Binding site residues']))
                    total = set(row['Binding site residues']).union(set(row2['Binding site residues']))
                    similarity = round(len(common) / len(total), 2)

                    done.append(sorted([row['key'], row2['key']]))
                    similarity_data.append((row['key'], row2['key'], similarity))
                    # print(f"{row['auth_comp_id_lig']} {row['auth_asym_id_lig']} {row['auth_seq_id_lig']} - {row2['auth_comp_id_lig']} {row2['auth_asym_id_lig']} {row2['auth_seq_id_lig']} : {similarity:.2f}")

        for a, b, sim in similarity_data:
            similarity_matrix.loc[a, b] = sim
            similarity_matrix.loc[b, a] = sim
        
        return similarity_matrix

    ligands = pd.read_csv('${boundMolecules}', dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
    similarity_matrix = pd.DataFrame()

    for lig in ligands[ligands['molecule_type'] == 'Ligand']['chem_comp_id'].unique():
        similarity_matrix = pd.concat([similarity_matrix, get_similarity(lig)], axis=0)

    if not similarity_matrix.empty:   
        similarity_matrix.to_csv('${pdb_id}_ligands_similarity.csv')

    """
}

// 18. Get missing residues close to ligands
process get_missing_residues {

    // In python3
    // Get missing residues that could be close to ligands

    label 'withdocker'
    tag "${pdb_id}"

    input:
        tuple val(pdb_id), path(complexcif), path(closeResidues)
    
    output:
        tuple val(pdb_id), stdout, emit: log

    script:
    """
    #!/usr/bin/python3

    from pdbecif.mmcif_tools import MMCIF2Dict
    import pandas as pd

    dic = MMCIF2Dict().parse('${complexcif}')['${pdb_id}'.upper()]
    try:
        try:
            missing_residues = pd.DataFrame(dic['_pdbx_unobs_or_zero_occ_residues'])
        except ValueError:
            missing_residues = pd.DataFrame(dic['_pdbx_unobs_or_zero_occ_residues'], index= list(dic['_pdbx_unobs_or_zero_occ_residues']['id']))

        missing_residues['key'] = missing_residues['auth_asym_id'] + '_' + missing_residues['auth_seq_id']
        
        close_residues = pd.read_csv('${closeResidues}', na_filter = False, dtype = {'auth_comp_id_lig': str, 'auth_seq_id_lig': str, 'auth_seq_id': str})
        #close_residues = close_residues[close_residues['distance'] == 5].drop_duplicates(['auth_asym_id', 'auth_seq_id']).reset_index(drop = True)
        close_residues['key_lig'] = close_residues['auth_comp_id_lig'] + ' ' + close_residues['auth_asym_id_lig'] + ' ' + close_residues['auth_seq_id_lig']
        close_residues['key'] = close_residues['auth_asym_id'] + '_' + close_residues['auth_seq_id']

        keys = []
        lig = {}
        for key in close_residues['key'].to_list():
            n = int(key.split('_')[1])
            c = key.split('_')[0]
            closed = [f'{c}_{i}' for i in range(n-1, n+2)]
            for close in closed:
                lig[close] = close_residues.loc[close_residues['key'] == key, 'key_lig'].values[0]
            keys += closed

        warning = [key for key in missing_residues['key'].to_list() if key in keys]

        if warning:
            for key in warning:
                res = missing_residues[missing_residues['key'] == key].reset_index(drop = True)
                
                print(f'    Warning: missing residue {res.loc[0,'auth_comp_id']} {res.loc[0,'auth_asym_id']} {res.loc[0,'auth_seq_id']} close to {lig[key]}')
        else:
            print('    No missing residue close to binding sites')
            
    except KeyError:
        print('    No missing residue close to binding sites')
    
    """
}

// 19. Runs PLIP to get protein-ligand interactions
process calculate_PLIP_interactions {

    // Runs PLIP on the ProToss-protonated complex, restricted to the rows of
    // bound_molecules.csv whose molecule_type is 'Ligand'

    label 'plip'
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), path(protossComplex), path(boundMolecules)

    output:
        path '*_plip_interactions.csv', optional: true
        tuple val(pdb_id), stdout, emit: log

    script:
    """
    #!/usr/bin/env python3

    import sys
    import pandas as pd

    pdb_id = "${pdb_id}"

    bm = pd.read_csv("${boundMolecules}", dtype = {'chem_comp_id':str}, keep_default_na=False, na_values = '')
    needed = {'chem_comp_id', 'chain_id', 'author_residue_number', 'molecule_type'}
    if not needed.issubset(bm.columns):
        print(f"    {pdb_id}_bound_molecules.csv is missing columns {sorted(needed - set(bm.columns))}.")
        sys.exit(0)

    ligand_rows = bm[bm['molecule_type'] == 'Ligand']
    targets = {
        (r['chem_comp_id'], r['chain_id'], str(r['author_residue_number']))
        for _, r in ligand_rows.iterrows()
    }

    if not targets:
        print(f"    No 'Ligand' rows in {pdb_id}_bound_molecules.csv - nothing to profile.")
        sys.exit(0)

    try:
        from plip.basic import config
        # PLIP runs OpenBabel's AddPolarHydrogens() on its input by default. The
        # ProToss complex already carries explicit hydrogens and assigned tautomers,
        # so that second pass protonates groups that should stay deprotonated
        config.NOHYDRO = True
        from plip.structure.preparation import PDBComplex
    except ImportError:
        print("    plip is not available in the container.")
        sys.exit(0)

    plip_complex = PDBComplex()
    plip_complex.load_pdb("${protossComplex}")
    plip_complex.analyze()

    rows = []
    for site, interaction_set in plip_complex.interaction_sets.items():
        comp, chain, resnr = site.split(':')
        if (comp, chain, resnr) not in targets:
            continue
        for hb in interaction_set.hbonds_pdon + interaction_set.hbonds_ldon:
            rows.append({'site': site, 'type': 'hbond', 'reschain': hb.reschain, 'resnr': hb.resnr, 'restype': hb.restype, 'distance': round(hb.distance_ad, 2)})
        for hp in interaction_set.hydrophobic_contacts:
            rows.append({'site': site, 'type': 'hydrophobic', 'reschain': hp.reschain, 'resnr': hp.resnr, 'restype': hp.restype, 'distance': round(hp.distance, 2)})
        for ps in interaction_set.pistacking:
            rows.append({'site': site, 'type': 'pi-stacking', 'reschain': ps.reschain, 'resnr': ps.resnr, 'restype': ps.restype, 'distance': round(ps.distance, 2)})
        for sb in interaction_set.saltbridge_lneg + interaction_set.saltbridge_pneg:
            rows.append({'site': site, 'type': 'salt-bridge', 'reschain': sb.reschain, 'resnr': sb.resnr, 'restype': sb.restype, 'distance': round(sb.distance, 2)})
        for hal in interaction_set.halogen_bonds:
            rows.append({'site': site, 'type': 'halogen-bond', 'reschain': hal.reschain, 'resnr': hal.resnr, 'restype': hal.restype, 'distance': round(hal.distance, 2)})
        for wb in interaction_set.water_bridges:
            rows.append({'site': site, 'type': 'water-bridge', 'reschain': wb.reschain, 'resnr': wb.resnr, 'restype': wb.restype, 'distance': round(wb.distance_aw, 2)})
        for mc in interaction_set.metal_complexes:
            rows.append({'site': site, 'type': 'metal-complex', 'reschain': mc.reschain, 'resnr': mc.resnr, 'restype': mc.restype, 'distance': round(mc.distance, 2)})

    target_labels = ', '.join('_'.join(t) for t in targets)
    if rows:
        pd.DataFrame(rows).to_csv(f"{pdb_id}_plip_interactions.csv", index=False)
        print(f"    PLIP found {len(rows)} typed interactions for {target_labels}.")
    else:
        print(f"    No PLIP interactions found for {target_labels}.")
    """
}

process report_log {
    cache false

    // copy all logs in a file
    tag "${pdb_id}"
    errorStrategy 'ignore'

    input:
        tuple val(pdb_id), val(status), val(passed)

    output:
        path('*.log')


    script:
    """
    exec > ${pdb_id}.log 2>&1
    
    echo "3 D B I O I N F O   P I P E L I N E"
    echo "==================================="
    echo "PDB : ${pdb_id}"
    echo
    echo "-----------------------------------"
    echo
    echo "${status}" 
    echo "==================================="
    echo
    echo "Completed at   : \$(date '+%Y-%m-%d %H:%M:%S')"
    echo

    # if good pdb, remove only empty files, else remove all but log
    if [ "${passed}" == "true" ];
    then
        find ${params.outdir}/${pdb_id[1..2]}/${pdb_id} -type f -empty -delete
    else
        find ${params.outdir}/${pdb_id[1..2]}/${pdb_id} ! -name '${pdb_id}.log' -type f -exec rm -f {} +
    fi
    """
}
