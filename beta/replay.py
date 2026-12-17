"""Run the certificate checks serially in an isolated copy of the release."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def manifest(path):
    result = {}
    for line in path.read_text(encoding='utf-8').splitlines():
        digest, name = line.split('  ', 1)
        file = Path(name)
        assert not file.is_absolute() and '..' not in file.parts and file not in result
        assert len(digest) == 64
        result[file] = digest
    assert result
    return result


def verify(folder, hashes):
    for name, expected in hashes.items():
        file = folder/name
        if file.is_symlink() or sha256(file.read_bytes()).hexdigest()!=expected:
            raise ValueError(f'Checksum mismatch for {name}')
    print('Verified SHA-256 for', len(hashes), 'files.', flush=True)


def check_core(w):
    folder = w/'reproduction_output'
    verify(folder, manifest(w/'beta/core.sha256'))
    def read(name):
        return json.loads((folder/name).read_text())
    a = read('e3_summary_7820.json')
    b = read('e1_e2_summary_7820.json')
    c = read('e1_complete_2635_summary.json')
    assert a['E3_certified_count']==7820 and a['row_test_count']==57885
    assert b['E1_and_E2_certified_count']==4874
    assert c['status_counts']=={'pass_integral_E1':2635}
    assert c['route_counts']=={'SNF_unit_invariants':2200,
        'augmented_curve_lattice_and_HRR':403,'uniform_stable_map_top_Chern_exclusion':32}
    print('Core certificate counts and hashes agree.', flush=True)


def construction(w):
    # The earlier archive includes its own copies of the starting data.
    # Compare these bytes with the current inputs before replaying it.
    work=w/'code/contractions'
    with zipfile.ZipFile(w/'data/contractions/inputs_and_certificates.zip') as z:
        for entry in z.infolist():
            name = Path(entry.filename)
            assert not name.is_absolute() and '..' not in name.parts
            if name.parts[:2] == ('verification','construction_chains') or name.name=='marked_partitions.json':
                assert not (work/name).is_file()
                z.extract(entry, work)
    chain=work/'verification/construction_chains'
    for name in ('cicy_criteria_input_7820.jsonl','cicy_certified_7509_original_and_working_confs.wl'):
        assert (chain/'data'/name).read_bytes()==(w/'data'/name).read_bytes()
    subprocess.run([sys.executable,'-B','-u','verify.py'],cwd=chain,check=True)


def replay(w,full):
    def py(path,*args):
        print('Running',path,*args,flush=True)
        file = w/path
        subprocess.run([sys.executable,'-B','-u',file.name,*args],cwd=file.parent,check=True)
    if full:
        py('code/check_E3.py')
        py('code/check_E1_E2.py')
        py('code/FINITE_PICARD_ACTION/check_E1.py','--workers','1')
        check_core(w)
        py('code/configuration_changes/verify_surface_rank.py')
        construction(w)

        checks='beta/checks/'
        py(checks+'check.py')
        py(checks+'extended_prime.py')
        py(checks+'extra/direct/crosscheck.py')
        py(checks+'extra/direct/fixed_direct.py')
        py(checks+'extra/direct/compare_direct.py')
        py(checks+'extra/picard/extended_e2chi.py')
        py(checks+'extra/picard/check_E3.py','--input','working_172.jsonl','--certificates',
           'results/e3.jsonl','--summary','results/e3_summary.json','--expected-count','172')
        for path in ('picard/prime','first/fixed','first/verify','second/certify',
                     'second/verify','checkstable','checksurface'):
            py(checks+'extra/'+path+'.py')
        py('beta/appendix_d/check.py')
        py('beta/appendix_d/independent.py')
        py(checks+'direct/check.py')
        py(checks+'ten/run.py')
        py(checks+'extended/check.py')
    py('beta/checks/extended/audit.py')
    py('beta/verify.py')


def main():
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError('Enable Python assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='rerun the numerical searches')
    opts=parser.parse_args()
    os.environ.pop('PYTHONOPTIMIZE',None)
    for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS',
                 'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[name]='1'
    hashes=manifest(ROOT/'SHA256SUMS')
    verify(ROOT,hashes)
    with tempfile.TemporaryDirectory(prefix='cicy_beta_') as tmp:
        w=Path(tmp)
        for file in hashes:
            (w/file).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(ROOT/file,w/file)
        replay(w,opts.full)
        verify(w,hashes)
    print('PASS', 'full computation' if opts.full else 'table checks')


if __name__=='__main__':
    main()
