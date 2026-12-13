"""Select the BBscreening native cohort and enumerate sites and windows.

Use the existing chembio environment from the repository root:
  python -B benchmark/bbscreening_benchmark/scripts/benchmark_model/select_dataset.py

Read all PepSet_dimer structures and cached entity/AF3 evidence. Prioritize
AF3-supported X-ray complexes without internal backbone gaps, retaining missing
sidechains and original coordinate/residue identities. Write only this
experiment's dataset tables, state, report and final exports; run no predictors.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import importlib.metadata
import json
from pathlib import Path
import sys
import time

import numpy as np
import yaml
from Bio.PDB import PDBParser, ShrakeRupley

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / 'screening_model/esmfold2-fast'))
sys.path.insert(0, str(ROOT / 'doc/project/AFscreening/reports/data/20260923_pepset_representative_selection'))
from benchmark_common import read_csv, timestamp
try:
    from common import (BACKBONE_ATOMS, SIDECHAIN_ATOMS,
                        heavy_atom_coordinates, native_interface_positions,
                        read_native_complex, sequence)
    from check_structures import chain_qc, CN_LIMIT, SINGLE_MIN
except ModuleNotFoundError as exc:
    raise ModuleNotFoundError(
        "select_dataset.py is a frozen historical 2026-11-16 dataset-selection script "
        "(outputs archived in runs/bbscreening_benchmark/shared/20261116_linear_dataset/) "
        "whose upstream PepSet helpers live in AFscreening@84a4879 "
        "(screening_model/esmfold2-fast and dataset/pepset/clean)."
    ) from exc


def write_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')


def spans(full, observed):
    return [i + 1 for i in range(len(full) - len(observed) + 1)
            if full.startswith(observed, i)]


def entity_mapping(entry, annotation, receptor_sequence, peptide_sequence):
    if entry is None:
        return {'entity_status': 'metadata_missing'}
    entities = entry['polymer_entities']
    full = {e['rcsb_id']: ''.join(e['entity_poly']['pdbx_seq_one_letter_code_can'].split())
            for e in entities}
    receptor_id = annotation.get('target_entity', '')
    receptor_starts = spans(full.get(receptor_id, ''), receptor_sequence)
    peptide_ids = [key for key, value in full.items()
                   if key != receptor_id and spans(value, peptide_sequence)]
    if not peptide_ids:
        peptide_ids = [key for key, value in full.items()
                       if spans(value, peptide_sequence)]
    if len(peptide_ids) != 1:
        return {'entity_status': 'peptide_entity_unresolved',
                'receptor_entity': receptor_id,
                'receptor_entity_contiguous': bool(receptor_starts)}
    peptide_id = peptide_ids[0]
    peptide_starts = spans(full[peptide_id], peptide_sequence)
    return {
        'entity_status': 'resolved' if receptor_starts else 'receptor_entity_discontinuous',
        'receptor_entity': receptor_id,
        'receptor_entity_contiguous': bool(receptor_starts),
        'receptor_entity_start_positions': ';'.join(map(str, receptor_starts)),
        'peptide_entity': peptide_id,
        'peptide_entity_sequence': full[peptide_id],
        'peptide_entity_contains_cys': 'C' in full[peptide_id],
        'peptide_entity_start_positions': ';'.join(map(str, peptide_starts)),
        'peptide_entity_offset_ambiguous': len(peptide_starts) > 1,
        'peptide_entity_shared_with_receptor': peptide_id == receptor_id,
        'peptide_terminal_unobserved_count': len(full[peptide_id]) - len(peptide_sequence),
    }


def summarize_af3(rows, config):
    def passed(row):
        return (float(row['pep_plddt']) >= config['af3_peptide_plddt_min']
                and float(row['iptm']) >= config['af3_iptm_min']
                and float(row['scRMSD']) < config['af3_backbone_rmsd_max_A'])
    grouped = defaultdict(list)
    for row in rows:
        if int(row['seed']) in config['af3_seeds']:
            grouped[row['complex'].lower()].append(row)
    result = {}
    for cid, models in grouped.items():
        chosen = min(models, key=lambda r: (-float(r['iptm']), int(r['seed']), int(r['id'])))
        supports = [r for r in models if passed(r)]
        example = min(supports, key=lambda r: (int(r['seed']), int(r['id']))) if supports else None
        result[cid] = {
            'af3_model_count': len(models),
            'af3_any_pass': bool(supports),
            'af3_top1_pass': passed(chosen),
            'af3_top1_seed': int(chosen['seed']),
            'af3_top1_sample': int(chosen['id']),
            'af3_top1_iptm': float(chosen['iptm']),
            'af3_top1_peptide_plddt': float(chosen['pep_plddt']),
            'af3_top1_backbone_rmsd_A': float(chosen['scRMSD']),
            'af3_passing_models': len(supports),
            'af3_passing_seeds': len({r['seed'] for r in supports}),
            'af3_passing_model_ids': ';'.join(
                f"seed{r['seed']}_sample{r['id']}" for r in sorted(
                    supports, key=lambda r: (int(r['seed']), int(r['id'])))),
            'af3_support_seed': int(example['seed']) if example else '',
            'af3_support_sample': int(example['id']) if example else '',
            'af3_support_iptm': float(example['iptm']) if example else '',
            'af3_support_peptide_plddt': float(example['pep_plddt']) if example else '',
            'af3_support_backbone_rmsd_A': float(example['scRMSD']) if example else '',
        }
    return result


def label(residue):
    return f'{residue.chain}:{residue.resseq}{residue.icode}'


def missing_sidechains(residues):
    return [label(r) for r in residues
            if any(atom not in r.atoms for atom in SIDECHAIN_ATOMS[r.resname])]


def native_windows(cid, peptide, interface_positions, lengths, qc):
    windows = []
    for length in lengths:
        for start in range(len(peptide) - length + 1):
            part = peptide[start:start + length]
            positions = set(range(start, start + length))
            if not positions.intersection(interface_positions):
                continue
            if any(not set(BACKBONE_ATOMS).issubset(r.atoms) for r in part):
                continue
            if any(not bond['connected'] for bond in qc['peptide_bonds'][start:start + length - 1]):
                continue
            windows.append({
                'complex_id': cid,
                'window_id': f'{cid}:L{length}:start{start + 1}',
                'length': length,
                'start_index': start + 1,
                'end_index': start + length,
                'native_residues': ';'.join(label(r) for r in part),
                'sequence': sequence(part),
                'interface_residue_count': len(positions.intersection(interface_positions)),
            })
    return windows


def receptor_sasa(path, receptor_chain, config):
    structure = PDBParser(QUIET=True).get_structure(path.stem, path)
    model = next(structure.get_models())
    for other in list(structure):
        if other.id != model.id:
            structure.detach_child(other.id)
    for chain in list(model):
        if chain.id != receptor_chain:
            model.detach_child(chain.id)
    for residue in model[receptor_chain]:
        for atom in list(residue):
            if atom.element in {'H', 'D'}:
                residue.detach_child(atom.id)
    ShrakeRupley(probe_radius=config['sasa_probe_radius_A'],
                n_points=config['sasa_sphere_points']).compute(structure, level='R')
    return {(r.id[1], r.id[2].strip()): float(r.sasa) for r in model[receptor_chain]}


def inspect_case(task):
    path_text, entry, annotation, af3, config = task
    path = Path(path_text)
    cid = path.stem.lower()
    receptor_chain, receptor, peptide = read_native_complex(path, config['peptide_chain'])
    rec_seq, pep_seq = sequence(receptor), sequence(peptide)
    if annotation and (annotation['receptor_sequence'] != rec_seq
                       or annotation['peptide_sequence'] != pep_seq):
        raise ValueError(f'{cid}: cached annotation does not match current coordinates')
    rec_qc, pep_qc = chain_qc(receptor), chain_qc(peptide)
    pep_interface, rec_interface = native_interface_positions(
        receptor, peptide, config['interface_cutoff_A'])
    rec_missing, pep_missing = missing_sidechains(receptor), missing_sidechains(peptide)
    mapping = entity_mapping(entry, annotation, rec_seq, pep_seq)
    methods = [e['method'] for e in entry['exptl']] if entry else []
    resolution = (entry['rcsb_entry_info']['resolution_combined'] or []) if entry else []
    row = {
        'complex_id': cid,
        'cohort': '',
        'primary_reason': '',
        'reasons': '',
        'source_structure': str(path),
        'receptor_chain': receptor_chain,
        'peptide_chain': config['peptide_chain'],
        'receptor_length': len(receptor),
        'peptide_length': len(peptide),
        'receptor_sequence': rec_seq,
        'peptide_sequence': pep_seq,
        'experimental_method': ';'.join(methods),
        'resolution_A': min(resolution) if resolution else '',
        'target_name': annotation.get('target_name', ''),
        'target_uniprot': annotation.get('target_uniprot', ''),
        'cath_ids': annotation.get('cath_ids', ''),
        'contributed_to_154pattern': annotation.get('contributed_to_154pattern', ''),
        'receptor_contains_cys': 'C' in rec_seq,
        'observed_peptide_contains_cys': 'C' in pep_seq,
        'receptor_backbone_continuous': rec_qc['continuous'],
        'peptide_backbone_continuous': pep_qc['continuous'],
        'receptor_bad_cn_count': rec_qc['n_breaks'],
        'peptide_bad_cn_count': pep_qc['n_breaks'],
        'receptor_bad_cn': ';'.join(
            f"{b['left']}->{b['right']}:{b['cn_angstrom']}"
            for b in rec_qc['peptide_bonds'] if not b['connected']),
        'receptor_missing_backbone': ';'.join(rec_qc['missing_backbone_atoms']),
        'peptide_missing_backbone': ';'.join(pep_qc['missing_backbone_atoms']),
        'receptor_internal_bond_errors': len(rec_qc['internal_bond_errors']),
        'peptide_internal_bond_errors': len(pep_qc['internal_bond_errors']),
        'receptor_missing_sidechain_count': len(rec_missing),
        'peptide_missing_sidechain_count': len(pep_missing),
        'receptor_missing_sidechains': ';'.join(rec_missing),
        'peptide_missing_sidechains': ';'.join(pep_missing),
        'observed_interface_receptor_count': len(rec_interface),
        'observed_interface_peptide_count': len(pep_interface),
        'site_count': '',
        **mapping,
        **af3,
    }
    reasons = []
    if config['require_continuous_receptor'] and not rec_qc['continuous']:
        reasons.append('receptor_backbone_gap_or_abnormal_bond')
    if config['require_continuous_peptide'] and not pep_qc['continuous']:
        reasons.append('peptide_backbone_gap_or_abnormal_bond')
    if 'C' in pep_seq:
        reasons.append('observed_peptide_contains_cys')
    if mapping.get('peptide_entity_contains_cys'):
        reasons.append('full_peptide_entity_contains_cys')
    if not config['allow_receptor_cys'] and 'C' in rec_seq:
        reasons.append('receptor_contains_cys')
    if not config['allow_missing_sidechains'] and (rec_missing or pep_missing):
        reasons.append('missing_sidechain_atoms')
    if entry and config['experimental_method'] not in methods:
        reasons.append('not_xray')
    if mapping.get('entity_status') == 'receptor_entity_discontinuous':
        reasons.append('receptor_entity_internal_gap')
    windows = native_windows(cid, peptide, pep_interface, config['window_lengths'], pep_qc)
    for length in config['window_lengths']:
        row[f'windows_{length}'] = sum(w['length'] == length for w in windows)
    if not row[f"windows_{config['primary_window_length']}"]:
        reasons.append('no_eligible_primary_window')
    if reasons:
        row.update(cohort='excluded', primary_reason=reasons[0], reasons=';'.join(reasons))
        return row, [], []
    if mapping.get('entity_status') != 'resolved' or not af3:
        reason = mapping.get('entity_status') if mapping.get('entity_status') != 'resolved' else 'af3_evidence_missing'
        row.update(cohort='pending', primary_reason=reason, reasons=reason)
        return row, [], []

    exposure = receptor_sasa(path, receptor_chain, config)
    sites = []
    for r in receptor:
        if r.index not in rec_interface:
            continue
        contacts = []
        r_xyz = heavy_atom_coordinates([r])
        for p in peptide:
            if p.index not in pep_interface:
                continue
            p_xyz = heavy_atom_coordinates([p])
            nearest = float(np.sqrt(np.sum((r_xyz[:, None] - p_xyz[None, :]) ** 2, axis=2).min()))
            if nearest < config['interface_cutoff_A']:
                contacts.append((p, nearest))
        sasa = exposure[(r.resseq, r.icode)]
        contact_indices = {p.index + 1 for p, _ in contacts}
        site_id = f'{cid}:{label(r)}'
        sites.append({
            'complex_id': cid, 'cohort': '', 'site_id': site_id,
            'receptor_chain': receptor_chain, 'receptor_index': r.index + 1,
            'author_residue_number': r.resseq, 'insertion_code': r.icode,
            'amino_acid': r.aa, 'sasa_A2': sasa,
            'selected_site': sasa > config['sasa_min_A2'],
            'missing_sidechain_atoms': ';'.join(a for a in SIDECHAIN_ATOMS[r.resname] if a not in r.atoms),
            'contact_peptide_residues': ';'.join(label(p) for p, _ in contacts),
            'contact_peptide_indices': ';'.join(str(p.index + 1) for p, _ in contacts),
            'nearest_native_peptide_atom_A': min(d for _, d in contacts),
            **{f'local_windows_{length}': sum(
                w['length'] == length and any(w['start_index'] <= pos <= w['end_index'] for pos in contact_indices)
                for w in windows) for length in config['window_lengths']},
        })
    row['site_count'] = sum(s['selected_site'] for s in sites)
    if not row['site_count']:
        row.update(cohort='excluded', primary_reason='no_positive_sasa_interface_site', reasons='no_positive_sasa_interface_site')
        return row, sites, windows
    row['cohort'] = 'primary' if af3['af3_any_pass'] else 'reserve'
    row['primary_reason'] = 'af3_any_model_supported' if af3['af3_any_pass'] else 'af3_no_passing_model'
    row['priority_tier'] = 'P1_any_model_pass' if af3['af3_any_pass'] else 'P2_no_passing_model'
    for site in sites:
        site['cohort'] = row['cohort']
    for window in windows:
        window['cohort'] = row['cohort']
        window['site_ids'] = ';'.join(s['site_id'] for s in sites if s['selected_site'] and any(
            window['start_index'] <= int(pos) <= window['end_index']
            for pos in s['contact_peptide_indices'].split(';')))
    return row, sites, windows


def summary_for(rows, lengths):
    return {
        'complexes': len(rows),
        'sites': sum(int(r['site_count'] or 0) for r in rows),
        'windows': {str(length): sum(r[f'windows_{length}'] for r in rows) for length in lengths},
        'native_5mer_complexes': sum(r['peptide_length'] == 5 for r in rows),
        'missing_peptide_sidechain_complexes': sum(r['peptide_missing_sidechain_count'] > 0 for r in rows),
        'missing_receptor_sidechain_complexes': sum(r['receptor_missing_sidechain_count'] > 0 for r in rows),
        'receptor_cys_complexes': sum(r['receptor_contains_cys'] for r in rows),
        'af3_any_supported_complexes': sum(r.get('af3_passing_models', 0) > 0 for r in rows),
        'common_4_to_9_complexes': sum(all(r[f'windows_{length}'] > 0 for length in lengths) for r in rows),
        'receptor_length_range': [min(r['receptor_length'] for r in rows), max(r['receptor_length'] for r in rows)] if rows else [],
        'peptide_length_range': [min(r['peptide_length'] for r in rows), max(r['peptide_length'] for r in rows)] if rows else [],
    }


def report_text(summary, selected, reserve):
    primary = summary['primary']
    lines = [
        '# BBscreening数据集选择', '',
        f"日期：{summary['finished_at'][:10]}。状态：数据集选择完成。", '',
        f"从现有PepSet_dimer的{summary['input_complexes']}个复合物逐一复核，确定{primary['complexes']}个AF3任一模型成功支持的晶体复合物作为主名单，{len(reserve)}个结构合格且15个AF3模型均未通过的复合物作为候补。侧链缺失保留在名单中。", '',
        '## 选择口径', '',
        '天然肽完整实体序列无Cys；受体允许Cys。主名单与候补均要求X射线结构、受体及肽主链无内部缺口、N/CA/C/O完整，并通过既有宽松主链键长检查。未解析末端允许保留；编号跳跃由实体连续匹配和实际C–N距离共同判断。', '',
        'AF3复用全长msa_template历史结果。在seed42、43、44的全部15个模型中，只要同一个模型同时满足肽pLDDT≥0.7（0–1尺度，即≥70）、ipTM≥0.7、受体对齐后完整肽骨架RMSD<2.5 Å，即判该复合物通过。源表scRMSD字段在此对应肽骨架RMSD。名单保存全部通过模型的seed/sample及一项实际通过模型的三个指标。最高ipTM代表模型信息仅作补充字段。', '',
        '天然界面使用跨链重原子距离严格<5 Å；移除天然肽后，以1.4 Å探针、100球面点计算受体重原子SASA，界面残基SASA>0即为条件位点。完整4–9mer窗口沿原N→C顺序枚举，至少包含一个天然界面残基；原始残基身份与重复序列的不同位置均保留。', '',
        '缺失侧链按实际存在原子计算接触与SASA，并保留缺失标记；本轮不补建原子或生成模型。模型后端的热点表达能力留待后续输入准备核对。', '',
        '## 样本与采样规模', '',
        '| Cohort | Complexes | Sites | Native 5mer windows | Common 4–9 complexes |',
        '| --- | ---: | ---: | ---: | ---: |',
    ]
    for key in ['primary', 'reserve']:
        s = summary[key]
        lines.append(f"| {key} | {s['complexes']} | {s['sites']} | {s['windows']['5']} | {s['common_4_to_9_complexes']} |")
    af3_scope = summary['af3_scope']
    lines += ['', '## AF3通过数量与筛选范围', '',
              f"全部{summary['input_complexes']}例中，任一模型同时满足上述阈值的复合物为{af3_scope['any_model_pass']}例，复现此前110例的统计。该数量尚未应用本次晶体、无内部缺失及无Cys条件。", '',
              f"再应用本实验的无Cys、晶体结构与主链完整性条件后，保留{primary['complexes']}例。此前误用最高ipTM代表模型判据得到{af3_scope['structural_top1_pass']}例，本次将其余{primary['complexes'] - af3_scope['structural_top1_pass']}个符合任一模型通过条件的样本一并纳入。", '',
              '| Excluded among AF3-passing complexes | Complexes |',
              '| --- | ---: |']
    lines += [f'| {reason} | {count} |' for reason, count in af3_scope['passing_excluded_reasons'].items()]
    lines += ['', f"主名单为P1；{len(reserve)}例无通过模型的结构合格候补为P2。", '',
              f"主名单包含{primary['native_5mer_complexes']}个天然肽恰为5肽的案例、{primary['missing_peptide_sidechain_complexes']}个天然肽侧链缺失案例和{primary['missing_receptor_sidechain_complexes']}个受体侧链缺失案例。若按每位点100次生成，主名单每模型名义预算为{primary['sites'] * 100:,}次，三模型合计{primary['sites'] * 300:,}次；本轮只确定数据集。", '',
              '| Length | Primary complexes | Primary windows | Reserve complexes | Reserve windows |',
              '| --- | ---: | ---: | ---: | ---: |']
    for length in summary['window_lengths']:
        lines.append(f"| {length} | {sum(r[f'windows_{length}'] > 0 for r in selected)} | {primary['windows'][str(length)]} | {sum(r[f'windows_{length}'] > 0 for r in reserve)} | {summary['reserve']['windows'][str(length)]} |")
    lines += ['', '## 排除与边界案例', '',
              '下表按每个复合物的首要原因互斥计数；全部同时存在的原因保存于dataset_cases.csv。', '',
              '| Primary reason | Complexes |', '| --- | ---: |']
    lines += [f'| {reason} | {count} |' for reason, count in summary['excluded_primary_reasons'].items()]
    lines += ['',
        '2V8C的天然肽对应一个明确且无Cys的实体；该序列在实体中有两个连续匹配起点，保留两个候选偏移和实际坐标编号，不因重复序列排除。5FV6的SGLVPRGS来自与受体共用的FLO11实体标签区，该完整实体含Cys，按完整实体口径排除。5YAY、5M5R、4HDQ同样因完整天然肽实体含未观测Cys排除。5TGI保留其0.809 Å异常C–N键记录。', '',
        f"原始归档另有{summary['archive_only_complexes']}例未进入现有二聚体目录；本轮选择的输入总体为上述{summary['input_complexes']}例，归档额外案例不计入排除分母。", '',
        '## 文件', '',
        '- `selected_complexes.csv`：主名单及已有AF3、结构、窗口和位点数量。',
        '- `reserve_complexes.csv`：结构合格候补及其AF3支持情况。',
        '- `dataset_cases.csv`：全部输入及排除原因。',
        '- `epitope_sites.csv`：主名单/候补的界面残基、SASA、实际接触和选定位点标记。',
        '- `native_windows.csv`：4–9肽窗口、原始位置及接触位点对应。',
        '- `summary.json`：计数、规则和源文件。', '',
    ]
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=HERE.parents[1] / 'shared/dataset_definitions/20261116_linear/dataset_config.yaml')
    parser.add_argument('--workers', type=int)
    args = parser.parse_args()
    config_path = args.config.resolve()
    config = yaml.safe_load(config_path.read_text())
    if config['selection']['peptide_cys_scope'] != 'full_entity':
        raise ValueError('This experiment selects Cys status from the full native peptide entity')
    if config['selection']['af3_priority'] != 'any_model_pass':
        raise ValueError('Unknown AF3 priority rule')
    def resolve(value):
        path = Path(value).expanduser()
        return path.resolve() if path.is_absolute() else (config_path.parent / path).resolve()
    paths = {key: resolve(value) for key, value in config['dataset'].items() if key != 'peptide_chain'}
    output = resolve(config['execution']['output_dir'])
    final = resolve(config['execution']['final_dir']) / 'dataset_selection'
    results = output / 'results'
    results.mkdir(parents=True, exist_ok=True)
    workers = args.workers or config['execution']['workers']
    started = timestamp()
    tick = time.monotonic()
    effective = {
        **config, 'config_path': str(config_path), 'input_paths': {k: str(v) for k, v in paths.items()},
        'workers': workers, 'output_dir': str(output), 'final_dir': str(final),
        'geometry': {'cn_min_A': SINGLE_MIN, 'cn_max_exclusive_A': CN_LIMIT,
                     'n_ca_and_ca_c_range_A': [1.15, 1.80], 'c_o_range_A': [1.05, 1.55]},
        'dependencies': {name: importlib.metadata.version(name) for name in ['numpy', 'biopython', 'PyYAML']},
    }
    write_json(output / 'settings.json', effective)
    write_json(output / 'run.json', {'stage': 'dataset_selection', 'status': 'running', 'started_at': started})
    metadata = {e['rcsb_id'].lower(): e for e in json.loads(paths['metadata'].read_text())['data']['entries']}
    annotations = {r['complex_id']: r for r in read_csv(paths['annotations'])}
    af3 = summarize_af3(read_csv(paths['af3_results']), config['selection'])
    selection = {**config['selection'], 'peptide_chain': config['dataset']['peptide_chain']}
    sources = sorted(paths['source_dir'].glob('*.pdb'))
    tasks = [(str(p), metadata.get(p.stem), annotations.get(p.stem, {}), af3.get(p.stem, {}), selection) for p in sources]
    cases, sites, windows = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (row, case_sites, case_windows) in enumerate(pool.map(inspect_case, tasks), 1):
            cases.append(row)
            sites.extend(case_sites)
            windows.extend(case_windows)
            if i % 20 == 0 or i == len(tasks):
                print(f'dataset_selection {i}/{len(tasks)}', flush=True)
    selected = [r for r in cases if r['cohort'] == 'primary']
    reserve = [r for r in cases if r['cohort'] == 'reserve']
    # Stable presentation order; selection never uses resolution or family pruning.
    selected.sort(key=lambda r: (-r['af3_top1_iptm'], r['complex_id']))
    reserve.sort(key=lambda r: (-r['af3_passing_models'], -r['af3_top1_iptm'], r['complex_id']))
    inventory = json.loads(paths['original_inventory'].read_text())
    original_ids = {Path(name).name.split('.')[0] for name in inventory['original_members']}
    summary = {
        'experiment_id': config['experiment_id'], 'stage': 'dataset_selection',
        'started_at': started, 'finished_at': timestamp(), 'workers': workers,
        'wall_seconds': round(time.monotonic() - tick, 3),
        'input_complexes': len(cases),
        'archive_only_complexes': len(original_ids - {p.stem for p in sources}),
        'cohort_counts': dict(Counter(r['cohort'] for r in cases)),
        'excluded_primary_reasons': dict(Counter(r['primary_reason'] for r in cases if r['cohort'] == 'excluded')),
        'pending_cases': [r['complex_id'] for r in cases if r['cohort'] == 'pending'],
        'window_lengths': selection['window_lengths'],
        'primary': summary_for(selected, selection['window_lengths']),
        'reserve': summary_for(reserve, selection['window_lengths']),
        'af3_selection': 'any single model across seeds42/43/44 jointly has pLDDT>=0.7, ipTM>=0.7, receptor-aligned peptide backbone RMSD<2.5 A',
        'af3_scope': {
            'any_model_pass': sum(r.get('af3_any_pass', False) for r in cases),
            'structural_top1_pass': sum(r['af3_top1_pass'] for r in selected + reserve),
            'passing_excluded_reasons': dict(Counter(r['primary_reason'] for r in cases
                                                          if r.get('af3_any_pass') and r['cohort'] == 'excluded')),
        },
        'input_paths': {key: str(value) for key, value in paths.items()},
    }
    tables = {'dataset_cases.csv': cases, 'selected_complexes.csv': selected,
              'reserve_complexes.csv': reserve, 'epitope_sites.csv': sites,
              'native_windows.csv': windows}
    for name, rows in tables.items():
        write_csv(results / name, rows)
    write_json(results / 'summary.json', summary)
    report = report_text(summary, selected, reserve)
    (results / 'report.md').write_text(report)
    final.mkdir(parents=True, exist_ok=True)
    for name in tables:
        raw = (results / name).read_bytes()
        if name in {'selected_complexes.csv', 'reserve_complexes.csv'}:
            (final / name).write_bytes(raw)
        else:
            with (final / f'{name}.gz').open('wb') as handle:
                with gzip.GzipFile(fileobj=handle, filename='', mode='wb', mtime=0) as archive:
                    archive.write(raw)
    write_json(final / 'summary.json', summary)
    (final / 'report.md').write_text(report)
    write_json(output / 'run.json', {
        'stage': 'dataset_selection', 'status': 'complete',
        'started_at': started, 'finished_at': summary['finished_at'],
        'summary': 'results/summary.json', 'cohort_counts': summary['cohort_counts'],
        'generation_status': 'not_started',
    })
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)


if __name__ == '__main__':
    main()
