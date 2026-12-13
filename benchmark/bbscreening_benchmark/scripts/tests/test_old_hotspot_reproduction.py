"""Exercise fixed historical TIP selection independently of current selection."""
from pathlib import Path
import subprocess
import sys

import yaml


BASE = Path(__file__).resolve().parents[2]


def test_each_old_experiment_preserves_fixed_tip_selection(tmp_path):
    code = r'''
from pathlib import Path
import sys
import numpy as np
import gemmi
sys.path.insert(0, sys.argv[1])
import benchmark_common as common
import gen_hot
assert common.TIP_ATOMS['I'] == 'CB,CG2'
assert common.TIP_ATOMS['T'] == 'CB,OG1'
assert common.TIP_ATOMS['Y'] == 'CZ,OH'
structure = gemmi.Structure()
model = gemmi.Model('1')
for chain_name, names in [('A', ['TYR', 'ILE']), ('L', ['ALA'])]:
    chain = gemmi.Chain(chain_name)
    for index, name in enumerate(names, 1):
        residue = gemmi.Residue()
        residue.name, residue.seqid = name, gemmi.SeqId(index, ' ')
        for atom_name in ['N', 'CA', 'C', 'O', 'CB'] + (['CZ', 'OH'] if name == 'TYR' else []):
            atom = gemmi.Atom()
            atom.name, atom.element = atom_name, gemmi.Element('O' if atom_name in ['O', 'OH'] else 'C')
            atom.pos = gemmi.Position(20 if atom_name in ['CZ', 'OH'] else (1 if chain_name == 'L' else 0), 0, 0)
            residue.add_atom(atom)
        chain.add_residue(residue)
    model.add_chain(chain)
structure.add_model(model)
gen_hot._read_structure = lambda _: structure
gen_hot.write_receptor = lambda *args: None
gen_hot.receptor_sasa = lambda *args: {('A', 1, ''): 1.0, ('A', 2, ''): 1.0}
gen_hot.crop_receptor = lambda *args: (np.array([True, True]), {'receptor_length': 2, 'retained_ranges': '1-2'})
rows, _, _, _ = gen_hot.prepare_complex((Path('case.pdb'), Path(sys.argv[2]), {'hotspot_distance_max_A': 5.0, 'require_positive_receptor_sasa': True, 'samples_per_hotspot': 100}))
assert len(rows) == 2
assert rows[0]['hotspot_atoms'] == 'CZ,OH'  # Backbone contact must not change the fixed TIP group.
assert rows[1]['hotspot_atoms'] == 'CB,CG2'
assert rows[1]['missing_hotspot_atoms'] == 'CG2'  # Missing TIP remains eligible and explicitly recorded.
'''
    experiments = sorted((BASE / 'rfd4/archive').glob('*old_hotspot_bb_ca_tsr_k16'))
    assert len(experiments) == 12
    implementation = BASE / 'scripts/old_hotspot'
    subprocess.run([sys.executable, '-B', '-c', code, str(implementation), str(tmp_path)], check=True)
    for experiment in experiments:
        launcher = (experiment / 'run.sh').read_text()
        assert 'scripts="$here/../../../scripts"' in launcher
        assert '"$scripts/old_hotspot/run_benchmark.py" --config "$here/config.yaml"' in launcher
        config = yaml.safe_load((experiment / 'config.yaml').read_text())['benchmark']
        assert config['model'] == 'rfd4'
        assert config['reference_type'] in experiment.name
        assert f"_{config['peptide_length']}mer_" in experiment.name
        assert (experiment / config['output_dir']).name == experiment.name
