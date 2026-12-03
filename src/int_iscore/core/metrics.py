"""
Core metrics and calculation functions for protein interface analysis.
"""

import os
import math
import string
import tempfile
import numpy as np
import itertools
from pathlib import Path
from Bio import PDB
import freesasa
MODELLER_ERROR = None
try:
    from modeller import *
    from modeller import soap_pp
    MODELLER_AVAILABLE = True
except Exception as _modeller_exc:  # package missing, or license key invalid
    MODELLER_AVAILABLE = False
    MODELLER_ERROR = str(_modeller_exc)
    soap_pp = None
from DockQ.DockQ import load_PDB, run_on_all_native_interfaces

# Import intercaat functions (vendored inside the package)
try:
    from .. import intercaat_functions as icaat
except ImportError:
    import intercaat_functions as icaat

# Atomic radii for clash detection 
atom_radii = {
    "C": 1.70, 
    "N": 1.55, 
    "O": 1.52,
    "S": 1.80,
    "F": 1.47, 
    "P": 1.80, 
    "CL": 1.75, 
    "MG": 1.73,
    'ILE  CD ': 1.70,
    'TRP  OT1': 1.52,
    'TRP  OT2': 1.52,
    'CD': 1.70,
    'OT1': 1.52,
    'OT2': 1.52,
    'CD ': 1.70,
}

def procheck_analysis(structure):
    """Perform Procheck-like Ramachandran analysis."""
    procheck = [
        "AFFFFFFFFFFAAAGGDDDDDGGGGGDDDDDGGGGA",
        "AFFFFFFFFFFFAAAGGDDDDDDDDDDDDDDGGGAA",
        "AFFFFFFFFFFFAAAGGGGDDDDDDDDDDDDGGAAA",
        "AAFFFFFFFFFFFAAAAGGDDDDDDDDDDDDGGGAA",
        "AAFFFFFFFFFFFFAAGGGDDDDDDDDDDDDGGGGA",
        "AAFFFFFFFFFFFAAAGGGDDDDDDDDDDDDDGGGA",
        "AAAFFFFFFFFFAAAAGGGDDDGGGGGGDDDDDGGA",
        "AAAAFFFFFFFAAAAAAGGGGGGGGGGGDDDDDGGA",
        "AAAAAFAAFAAAAAAAAGGGGGGGAAGGDDDDDGGA",
        "AAAAAAAAAAAAAAGGGGGGGAAAAGGGDDDDDGGG",
        "AAAAAAAAAAAAGGGGGGGGGAAAAGGGDDDDDGGG",
        "GAAAAAAAAAAAAGGDDDDGGGAAAGGGGDDDDGGG",
        "GGAAAAAAAAAAAGGDDDDGGAAAAAAGGDDDDGGG",
        "GGAAAAAAAAAAGGGDDDDGGAAFAAGGGDDDDGGG",
        "GAAAAAAAAAAAGGGDDDDGGGAFFAGGGDDDDGGG",
        "GAAAAAAFAAAAAGGGDDDGGGAAAAAGGDDDDGGG",
        "GAAAAAFFFFAAAGGGGDDDGGGAAAGGGDDDDGGG",
        "GAAAAAFFFFFAAAGGGDDDGGGGAAAGGDDDDGGG",
        "GAAAAFFFFFFFAAAGGGDDGGGAGAAGGDDDDGGG",
        "GAAAAAFFFFFFFAAGGGGDGGGGGGGGGDDDDGGG",
        "GGAAAAFFFFFFFFAAGGGDGGGGGGGGGDDDDGGG",
        "GGAAAAAFFFFFFFAAAGGGDDDDDDDDDDDDDGGG",
        "GGGAAAAAFFFFFFFAAGGGDDDDDDDDDDDDDGGG",
        "GAAAAAAAAFFFFFFAAAGGGDDDDDDDDDDDDGGG",
        "AAGAAAAAAAAFFFFAAAGGGDDDDDDDDDDDDGGG",
        "GGGAAAAAAAAAAAAAAAAGGDDDDDDDDDDDDGGG",
        "GGGGGAAAAAAAAAAAAAGGGDDDDDDDDDDDDGGG",
        "DGGGGAAAAAAAAAAGGGGGGDDDDDDDDDDDDDDD",
        "DDDGGGGGGGGAGGGGGGGGDDDDDDDDDDDDDDDD",
        "DDDGGGGAAGGGGGGGGDDDDDDDDDDDDDDDDDDD",
        "GGGGGAAGGGGGGGDDDDDDDGGGGGDDDDDDDDDD",
        "GGGGGGAAAAGGGGDDDDDDDGGGGGDDDDDDDDDD",
        "GAAAGAAAAAGGGGGDDDDDDGGAGGGDDDDDDDDD",
        "GAAAAAAAAAAGGGGDDDDDDGGAGGGDDDDDDGGG",
        "GAAAAAAAAAAAAGGDDDDDDGGAAGGDDDDDDGGG",
        "AAAAAAAAAAAAAGGDDDDDDGGGGGGDDDDDDGGA"
    ]
    residues_count = {
        "F": 0, "A": 0, "G": 0, "D": 0,
        "gly": 0, "pro": 0, "end_res": 0,
        "total": 0, "T": 0,
    }
    residues_tags = []
    color_type = {'F': 'gray', 'A': 'lightskyblue', 'G': 'lightgreen', 'D': 'lightcoral'}

    for model in structure:
        for chain in model:
            polypeptides = PDB.CaPPBuilder().build_peptides(chain)
            for poly in polypeptides:
                phi_psi = poly.get_phi_psi_list()
                for res_idx, residue in enumerate(poly):
                    residue_tags = {}
                    phi, psi = phi_psi[res_idx]
                    if not (phi and psi):
                        residue_tags["region"] = "end_res"
                        residues_tags.append(residue_tags)
                        continue
                    
                    phi_str = "%.2f" % (phi / math.pi * 180)
                    psi_str = "%.2f" % (psi / math.pi * 180)
                    residue_tags.update({
                        "resname": residue.resname,
                        "position": str(residue.id[1]),
                        "phi": phi, "psi": psi,
                        "phi_str": phi_str, "psi_str": psi_str
                    })
                    
                    if residue.resname == "GLY":
                        residue_tags["region"] = "gly"
                    elif residue.resname == "PRO":
                        residue_tags["region"] = "pro"
                    else:
                        region = procheck[int(18 - psi / math.pi * 18)][int(phi / math.pi * 18 + 18)]
                        residue_tags["region"] = region
                    residues_tags.append(residue_tags)

    for res_tags in residues_tags:
        residues_count["total"] += 1
        if res_tags["region"] == "end_res":
            residues_count["end_res"] += 1
            continue
        if res_tags.get("resname") == "GLY":
            residues_count["gly"] += 1
        elif res_tags.get("resname") == "PRO":
            residues_count["pro"] += 1
        else:
            region = res_tags["region"]
            if region in residues_count:
                residues_count[region] += 1
                
    residues_count["T"] = sum([residues_count[k] for k in ("F", "A", "G", "D")])
    if residues_count["T"] > 0:
        for k in ("F", "A", "G", "D"):
            count = residues_count[k]
            residues_count[k] = (count, f'{count / residues_count["T"] * 100:.2f}%')
    
    return residues_count

def count_clashes(structure, chain_info, clash_cutoff=0.4, *, include_clashes=True):
    """Calculate atomic clashes and buried surface area."""
    query_chains = chain_info[0]
    partner_chains = chain_info[1]
    
    # Handle both list and string inputs for chains
    if isinstance(query_chains, str): query_chains = [query_chains]
    if isinstance(partner_chains, str): partner_chains = [partner_chains]
    
    q_atoms = []
    for q_id in query_chains:
        if q_id in structure[0]:
            q_atoms.extend(extract_atoms(structure[0][q_id]))
            
    p_atoms = []
    for p_id in partner_chains:
        if p_id in structure[0]:
            p_atoms.extend(extract_atoms(structure[0][p_id]))
            
    sasa_q = calculate_sasa(q_atoms) if q_atoms else 0
    sasa_p = calculate_sasa(p_atoms) if p_atoms else 0
    complex_atoms = q_atoms + p_atoms
    sasa_complex = calculate_sasa(complex_atoms) if complex_atoms else 0

    bsa = (sasa_q + sasa_p - sasa_complex) / 2
    if not include_clashes:
        return None, bsa
    
    clash_cutoffs = {i + "_" + j: (clash_cutoff * (atom_radii[i] + atom_radii[j])) 
                     for i in atom_radii for j in atom_radii}

    selected_ids = {id(atom) for atom in complex_atoms}
    atoms = [x for x in structure.get_atoms() if id(x) in selected_ids and x.element in atom_radii]
    coords = np.array([a.coord for a in atoms], dtype="d")
    kdt = PDB.kdtrees.KDTree(coords)

    clashes = []
    for atom_1 in atoms:
        kdt_search = kdt.search(np.array(atom_1.coord, dtype="d"), max(clash_cutoffs.values()))
        potential_clash = [(a.index, a.radius) for a in kdt_search]

        for ix, atom_distance in potential_clash:
            atom_2 = atoms[ix]
            if atom_1.parent.id == atom_2.parent.id:
                continue
            elif (atom_2.name == "C" and atom_1.name == "N") or (atom_2.name == "N" and atom_1.name == "C"):
                continue
            elif (atom_2.name == "SG" and atom_1.name == "SG") and atom_distance > 1.88:
                continue

            if atom_distance < clash_cutoffs[atom_2.element + "_" + atom_1.element]:
                clashes.append((atom_1, atom_2))

    return len(clashes) // 2, bsa

def calculate_sasa(atoms):
    """Calculate SASA for a list of atoms."""
    if not atoms:
        return 0
    atom_coords = []
    curr_radii = []
    for atom in atoms:
        atom_coords += [atom.coord[0], atom.coord[1], atom.coord[2]]
        curr_radii.append(atom_radii.get(atom.element, 1.70))
    result = freesasa.calcCoord(atom_coords, curr_radii)
    return result.totalArea()

def extract_atoms(chain):
    """Extract all atoms from a chain."""
    atoms = []
    for residue in chain:
        for atom in residue:
            atoms.append(atom)
    return atoms

def _read_contpref(contpref_file):
    """Read contact preference matrix."""
    aa = ['ILE','VAL','LEU','PHE','CYS','MET','ALA','GLY','THR','SER','TRP','TYR','PRO','HIS','GLU','GLN','ASP','ASN','LYS','ARG']
    if not os.path.exists(contpref_file):
        # Default to ones if file missing, though in practice it should be there
        return aa, np.ones((20, 20))
    mat = np.loadtxt(contpref_file)
    return aa, mat

def contact_detect(file_name, chain_info):
    """Detect inter-chain contacts using Voronoi tessellation."""
    qc = chain_info[0]
    ic = chain_info[1]
    
    if isinstance(qc, str): qc = [qc]
    if isinstance(ic, str): ic = [ic]
    
    pdb_dir = os.path.dirname(os.path.abspath(file_name)) or '.'
    pdb = icaat.parse(os.path.basename(file_name), (qc + ic), pdb_dir)
    coordinates = []
    for line in pdb:
        coordinates.append([line[8], line[9], line[10]])

    contacts = icaat.run_voro(coordinates)
    pdbAtomClass = icaat.appendAtomClasses(pdb)

    match = []
    count1 = 0
    for buddies in contacts:
        if pdb[count1][5] not in qc:
            count1 += 1
            continue
        for buddy_idx in buddies:
            if pdb[buddy_idx][5] not in ic:
                continue
            XYZ1 = [pdb[count1][2][0:2], float(pdb[count1][8]), float(pdb[count1][9]), float(pdb[count1][10])]
            XYZ2 = [pdb[buddy_idx][2][0:2], float(pdb[buddy_idx][8]), float(pdb[buddy_idx][9]), float(pdb[buddy_idx][10])]
            Ad, Vd = icaat.inter(XYZ1, XYZ2, 1.4)
            class1 = pdbAtomClass[count1]
            class2 = pdbAtomClass[buddy_idx]
            
            atom1 = '{0:<3} {1:>5} {2} {3:<4}'.format(pdb[count1][4], pdb[count1][6], pdb[count1][5], pdb[count1][2])
            atom2 = '{0:<3} {1:>5} {2} {3:<4}'.format(pdb[buddy_idx][4], pdb[buddy_idx][6], pdb[buddy_idx][5], pdb[buddy_idx][2])
            Line = '{0} | {1} | {2:<4} |    {3}   {4}'.format(atom1, atom2, str(round(Ad, 2)), str(class1), str(class2))
            
            if icaat.compatible(class1, class2):
                if Ad < Vd and Ad < 5 and not any((atom1 + atom2) in sub for sub in match):
                    match.append(Line)
        count1 += 1

    newMatch = icaat.filterMatch(match, pdb, qc, 4, 'no')
    pairs = []
    interface_residues = []
    for pair in newMatch:
        curr_pre = pair.split(' ')
        curr = [element for element in curr_pre if element != '' and element != '|']
        pairs.append((curr[0], curr[4]))
        res1 = f'{curr[1]}_{curr[2]}'
        res2 = f'{curr[5]}_{curr[6]}'
        if res1 not in interface_residues: interface_residues.append(res1)
        if res2 not in interface_residues: interface_residues.append(res2)
        
    return pairs, interface_residues

_SVM_MODEL_CACHE = {}
_CP_MODELS_CACHE = {}


def _parse_svm_model(path):
    """Parse an SVM-light regression model (dense 210-feature CPscore models).

    The bundled models use the RBF kernel and store full feature vectors, so the
    model body can be parsed as one flat numeric block. Prediction is pure numpy,
    which avoids the Linux-only svm_classify binary and POSIX shell usage.
    """
    with open(path, 'rb') as f:
        header = [f.readline() for _ in range(11)]
        body = f.read()

    nums = []
    for line in header:
        part = line.split(b'#')[0].strip()
        if part and part != b'empty':
            try:
                nums.append(float(part))
            except ValueError:
                pass
    if len(nums) != 9:
        raise RuntimeError(f'Unsupported SVM model header in {path}: {nums}')
    _ktype, _d, gamma, _s, _r, _totwords, _totdoc, svnum, threshold = nums
    nsv = int(svnum) - 1

    body = body.replace(b'#', b'').replace(b':', b' ')
    arr = None
    try:
        import io
        import pandas as pd
        df = pd.read_csv(io.BytesIO(body), sep=r'\s+', header=None,
                         dtype=np.float64, engine='c')
        arr = df.values
    except Exception:
        arr = None
    if arr is None or arr.ndim != 2 or arr.shape[1] != 421:
        flat = np.fromstring(body.decode('ascii'), sep=' ').astype(np.float64)
        if flat.size != nsv * 421:
            raise RuntimeError(f'Unsupported SVM model layout in {path}')
        arr = flat.reshape(nsv, 421)
    if arr.shape[0] != nsv:
        raise RuntimeError(f'Unexpected support-vector count in {path}')

    expected = np.arange(1, 211)
    if not (np.array_equal(arr[0, 1::2], expected) and np.array_equal(arr[-1, 1::2], expected)):
        raise RuntimeError(f'Sparse SVM models are not supported: {path}')

    return {
        'coef': arr[:, 0].astype(np.float64),
        'Y': arr[:, 2::2].astype(np.float32),
        'b': float(threshold),
        'g': float(gamma),
    }


def _load_svm_model(path):
    """Load an SVM model, using a fast .npz cache next to the model file."""
    cached = _SVM_MODEL_CACHE.get(path)
    if cached is not None:
        return cached

    model = None
    cache_path = path + '.svm64v2.npz'
    try:
        if os.path.getmtime(cache_path) >= os.path.getmtime(path):
            with np.load(cache_path) as z:
                model = {'coef': z['coef'], 'Y': z['Y'], 'b': float(z['b']), 'g': float(z['g'])}
    except (OSError, KeyError, ValueError):
        model = None

    if model is None:
        model = _parse_svm_model(path)
        try:
            np.savez(cache_path, **model)
        except OSError:
            pass

    model['sq'] = np.einsum('ij,ij->i', model['Y'], model['Y'], dtype=np.float64)
    _SVM_MODEL_CACHE[path] = model
    return model


def _get_cp_models(models_dir):
    """Load all CPscore SVM models from a directory (cached)."""
    if models_dir in _CP_MODELS_CACHE:
        return _CP_MODELS_CACHE[models_dir]
    models = []
    if os.path.isdir(models_dir):
        for name in sorted(os.listdir(models_dir)):
            if name.endswith('.model'):
                models.append(_load_svm_model(os.path.join(models_dir, name)))
    _CP_MODELS_CACHE[models_dir] = models
    return models


def _svm_predict(model, x):
    """Evaluate an RBF SVM-light regression model: sum(alpha*y*K) - b."""
    d2 = model['sq'] + float(x @ x) - 2.0 * (model['Y'] @ x)
    np.maximum(d2, 0.0, out=d2)
    return float(model['coef'] @ np.exp(-model['g'] * d2) - model['b'])


def dp2_and_cpscore(file_name, chain_info):
    """Calculate CPscore with the bundled RBF SVM models (pure numpy)."""
    all_pairs, interface_residues = contact_detect(file_name, chain_info)

    contpref_path = 'svmlight/contpref.mat'
    if not os.path.exists(contpref_path):
        base_dir = Path(__file__).parent.parent.parent.parent
        contpref_path = str(base_dir / 'svmlight' / 'contpref.mat')

    aa, mat = _read_contpref(contpref_path)

    pairs = {}
    unique_residue_pairs = [tuple(sorted(pair)) for pair in all_pairs]
    for pair in unique_residue_pairs:
        key = f'{pair[0]}:{pair[1]}'
        pairs[key] = pairs.get(key, 0) + 1

    features = np.zeros(210, dtype=np.float64)
    for i, pair in enumerate(unique_residue_pairs[:210]):
        try:
            probability = mat[aa.index(pair[0])][aa.index(pair[1])]
        except ValueError:
            probability = 1.0
        count_pair = pairs[f'{pair[0]}:{pair[1]}']
        features[i] = float(count_pair) * probability / len(all_pairs) if all_pairs else 0.0

    models_dir = 'svmlight/SVMmodels.CPscore'
    if not os.path.isdir(models_dir):
        base_dir = Path(__file__).parent.parent.parent.parent
        models_dir = str(base_dir / 'svmlight' / 'SVMmodels.CPscore')

    preds = [_svm_predict(model, features) for model in _get_cp_models(models_dir)]
    CPscore = float(np.mean(preds)) if preds else 0.0
    return CPscore, interface_residues, len(unique_residue_pairs)

def calculate_dockq(model_name, reference, model_chains, reference_chains):
    """Calculate DockQ score."""
    model = load_PDB(model_name)
    native = load_PDB(reference)
    
    chain_pairs = []
    for m_chain in model_chains:
        temp = []
        for r_chain in reference_chains:
            temp.append({r_chain: m_chain})
        chain_pairs.append(temp)
        
    combined_list = []
    for combination in itertools.product(*chain_pairs):
        combined_dict = {}
        for element in combination:
            combined_dict.update(element)
        combined_list.append(combined_dict)
        
    combined_list = [c for c in combined_list if len(c) == 2]
    
    dockq_values = []
    for chain_map in combined_list:
        results = run_on_all_native_interfaces(model, native, chain_map=chain_map)
        if results and results[0]:
            for key in results[0]:
                val = results[0][key].get('DockQ', 0)
                dockq_values.append(val)
                
    return max(dockq_values) if dockq_values else 0.0

def convert_and_soap(model, reference, *, strict=False):
    """Convert structure and calculate SOAP/DOPE scores."""
    if not MODELLER_AVAILABLE:
        detail = f" ({MODELLER_ERROR})" if MODELLER_ERROR else ""
        raise RuntimeError(
            "MODELLER is required for SOAP/DOPE scoring; set the license key in "
            r"%CONDA_PREFIX%\Library\modeller\modlib\modeller\config.py" + detail
        )
    env = Environ()
    env.libs.topology.read(file='$(LIB)/top_heav.lib')
    env.libs.parameters.read(file='$(LIB)/par.lib')
    
    # Create output directory if it doesn't exist
    if not os.path.exists('all_pdb'):
        os.makedirs('all_pdb')
        
    model_path = Path(model)
    new_filename = f"{model_path.parent.name}_{model_path.stem}.pdb"
    new_path = os.path.join('all_pdb', new_filename)
    
    mdl = Model(env, file=model)
    dope_scores = []
    for chain in mdl.chains:
        with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as handle:
            temp_chain_path = handle.name
        try:
            Selection(chain).write(file=temp_chain_path)
            single_chain_model = Model(env, file=temp_chain_path)
            dope_scores.append(single_chain_model.assess_normalized_dopehr())
        finally:
            if os.path.exists(temp_chain_path):
                os.remove(temp_chain_path)
    dope = float(np.sum(dope_scores)) if dope_scores else 0.0
    mdl.write(file=new_path)
    
    sp = soap_pp.PairScorer()
    atmsel = Selection(mdl.chains[0])
    try:
        score = atmsel.assess(sp)
    except Exception:
        if strict:
            raise
        score = 0.0
        
    model_chains = [c.name for c in mdl.chains]

    ref_chains = []
    if reference is not None and os.path.exists(reference):
        ref_mdl = Model(env, file=reference)
        ref_chains = [c.name for c in ref_mdl.chains]

    return score, model_chains, ref_chains, new_path, dope


def _to_wsl_path(path):
    """Map a Windows path to its /mnt/<drive>/... path inside WSL."""
    import os
    from pathlib import Path
    p = Path(path).resolve()
    return '/mnt/' + p.drive.rstrip(':').lower() + str(p)[len(p.drive):].replace('\\', '/')


def _run_frustratometer_wsl(tmpdir, run_pl, pdb_name, mode, k, timeout=600):
    """Run the Linux-only frustratometer pipeline inside WSL (Windows host).

    The bundled lmp_serial binaries are Linux ELF builds and the pipeline uses
    POSIX shell chaining, so on Windows it must run inside WSL. A persistent
    venv in the WSL home provides Biopython for the AWSEM helpers.
    """
    import shlex
    import subprocess

    distro = os.environ.get('INT_ISCORE_WSL_DISTRO', 'Ubuntu')
    script = f'''set -e
VENV="$HOME/.int_iscore_frust_venv"
if [ ! -x "$VENV/bin/python" ]; then
  python3 -m venv "$VENV"
  curl -sS https://bootstrap.pypa.io/get-pip.py -o /tmp/get-pip.py
  "$VENV/bin/python" /tmp/get-pip.py -q
fi
"$VENV/bin/python" -c "import Bio" 2>/dev/null || "$VENV/bin/python" -m pip install -q --disable-pip-version-check biopython
export PATH="$VENV/bin:${{INT_ISCORE_EC_PREFIX:-$HOME/.local/share/int-iscore-ec}}/bin:$PATH"
cd {shlex.quote(_to_wsl_path(tmpdir))}
perl {shlex.quote(_to_wsl_path(run_pl))} {shlex.quote(pdb_name)} {shlex.quote(mode)} {shlex.quote(k)}
'''
    script_path = os.path.join(tmpdir, '_run_frust_wsl.sh')
    with open(script_path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(script)
    return subprocess.run(
        ['wsl.exe', '-d', distro, '--', 'bash', _to_wsl_path(script_path)],
        capture_output=True, text=True, encoding='utf-8', errors='replace',
        timeout=timeout,
    )


def compute_frustration_score(
    pdb_path: str,
    partner_chains: list = None,
    mode: str = "configurational",
    electrostatics_k: int = 0,
    scripts_dir: str = None,
    *,
    strict: bool = False,
) -> float:
    """Compute configurational frustration score using frustratometer2.

    Wraps the Perl-based RunFrustratometer.pl (AWSEM/LAMMPS pipeline) to
    calculate residue-level frustration indices for a PDB structure, then
    sums the indices for inter-chain residue pairs (interface frustration).

    Args:
        pdb_path: Path to input PDB file.
        partner_chains: List of chain IDs that form the interaction partner.
                        If None, sums all inter-chain frustration indices.
        mode: Frustratometer mode (default: "configurational").
        electrostatics_k: Electrostatics constant (0 = disabled).
        scripts_dir: Path to frustratometer2-master/Scripts directory.
                     Auto-detected from int-iScore repo root if None.

    Returns:
        Summed frustration score (float), or 0.0 on failure.

    Integration (2026-05-09):
        Replaces the legacy hardcoded frustration_score=0 placeholder in
        md_snapshots.py. Connects the frustratometer2-master Perl pipeline
        into the active int-iScore scoring workflow.
    """
    import os
    import shutil
    import subprocess
    import tempfile
    from pathlib import Path

    if not os.path.exists(pdb_path):
        if strict:
            raise FileNotFoundError(pdb_path)
        return 0.0

    if scripts_dir is None:
        # Auto-detect: assumes frustratometer2-master is in repo root
        repo_root = Path(__file__).resolve().parents[3]
        scripts_dir = os.path.join(repo_root, "frustratometer2-master", "Scripts")

    if not os.path.exists(scripts_dir):
        if strict:
            raise FileNotFoundError(scripts_dir)
        print(f"Frustratometer scripts not found: {scripts_dir}")
        return 0.0

    run_pl = os.path.join(scripts_dir, "..", "RunFrustratometer.pl")
    if not os.path.exists(run_pl):
        if strict:
            raise FileNotFoundError(run_pl)
        print(f"RunFrustratometer.pl not found: {run_pl}")
        return 0.0

    pdb_name = os.path.basename(pdb_path)
    base_name = os.path.splitext(pdb_name)[0]

    tmpdir = tempfile.mkdtemp(prefix="frust_")
    try:
        # Copy PDB to temp working directory
        work_pdb = os.path.join(tmpdir, pdb_name)
        shutil.copy2(pdb_path, work_pdb)

        # Run frustratometer (WSL on Windows: ELF lmp + POSIX shell pipeline)
        if os.name == 'nt' and os.environ.get('INT_ISCORE_FRUSTRATOMETER_WSL', '1') != '0':
            result = _run_frustratometer_wsl(
                tmpdir, run_pl, pdb_name, mode, str(electrostatics_k), timeout=600
            )
        else:
            cmd = ["perl", run_pl, pdb_name, mode, str(electrostatics_k)]
            result = subprocess.run(
                cmd,
                cwd=tmpdir,
                capture_output=True,
                text=True,
                encoding='utf-8',
                errors='replace',
                timeout=600,
            )
        if result.returncode != 0:
            if strict:
                raise RuntimeError(f"Frustratometer exited {result.returncode}: {result.stderr[-1500:]}")
            print(f"Frustratometer command failed (rc={result.returncode}): "
                  f"{(result.stderr or '')[-500:]}")

        # Parse output: {pdb}.done/{pdb}_configurational
        output_file = os.path.join(
            tmpdir, f"{pdb_name}.done", f"{base_name}_{mode}"
        )

        if not os.path.exists(output_file):
            # Try alternate naming patterns
            alt_patterns = [
                os.path.join(tmpdir, f"{pdb_name}.done", f"{pdb_name}_{mode}"),
            ]
            for alt in alt_patterns:
                if os.path.exists(alt):
                    output_file = alt
                    break
            else:
                if strict:
                    raise RuntimeError(f"Frustratometer output missing: {(result.stdout + result.stderr)[-2000:]}")
                print(f"Frustratometer output not found for {pdb_name}")
                return 0.0

        # Parse frustration indices
        # Format: #Res1 Res2 ChainRes1 ChainRes2 DensityRes1 DensityRes2
        #         AA1 AA2 NativeEnergy DecoyEnergy SDEnergy FrstIndex Welltype FrstState
        frustration_sum = 0.0
        with open(output_file, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split()
                if len(parts) < 14:
                    continue

                chain1 = parts[2]
                chain2 = parts[3]

                # Skip intra-chain (same chain) residue pairs
                if chain1 == chain2:
                    continue

                # If partner_chains specified, only count pairs involving partner
                if partner_chains is not None:
                    if chain1 not in partner_chains and chain2 not in partner_chains:
                        continue

                # RenumFiles.pl writes FrstIndex after SDEnergy.
                try:
                    frst_index = float(parts[11])
                    frustration_sum += frst_index
                except (ValueError, IndexError):
                    continue

        return frustration_sum

    except subprocess.TimeoutExpired:
        if strict:
            raise
        print(f"Frustratometer timed out for {pdb_name}")
        return 0.0
    except Exception as e:
        if strict:
            raise
        print(f"Frustratometer error for {pdb_name}: {e}")
        return 0.0
    finally:
        # Clean up temp directory
        shutil.rmtree(tmpdir, ignore_errors=True)
