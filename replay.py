"""Offline replay of the Platynereis analysis in a disposable directory."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time

BASE = Path(__file__).resolve().parent
INPUTS = ('bbb5ddb9ec0b7a94189e9059e9935e230ca1821199cf4a0d64ea5d98c66af0b1',
          'a521f68302da9dab58cc65386d412bf4cb1ab745913f1e5ebff31950fc9933a3')
ROWS = ('pairs','lossrows','tailrows','readingrows','medrows','nestrows',
        'lockrows','caprows','hiddenrows','limitrows','checkedpairs','tworows',
        'sample','radiusrows','balancerows','landrows','queryrows','levels','clocksizes',
        'caps','anomalyrows','sixrows')
EPOCH = '1798279200'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def manifest():
    path=BASE/'MANIFEST.sha256'
    if not path.exists():
        print('Working copy without file manifest',flush=True)
        return
    pairs=[s.split('  ',1) for s in path.read_text().splitlines()]
    names={n for _,n in pairs}
    files={p.relative_to(BASE).as_posix() for p in BASE.rglob('*')
           if p.is_file() and p!=path and '.git' not in p.relative_to(BASE).parts and '__pycache__' not in p.parts and p.name!='.DS_Store'}
    if names!=files or len(pairs)!=len(files):
        raise RuntimeError(('manifest membership mismatch', sorted(names^files)))
    for digest,name in pairs:
        f=BASE/name
        if f.is_symlink() or sha(f)!=digest:
            raise RuntimeError('file integrity failure '+name)
    print('PASS manifest',len(files),'files',flush=True)

def duplicate(source,target):
    if source.is_symlink() or not source.is_file():
        raise ValueError('Expected regular file '+source.name)
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(source,target)

def replay(temp,o):
    env=os.environ.copy()
    for k in ('PYTHONHOME','PYTHONPATH','PYTHONOPTIMIZE','PYTHONSTARTUP','PYTHONINSPECT'):
        env.pop(k,None)
    env.update(PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',MPLBACKEND='Agg',
               PYTHONHASHSEED='0',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
               VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',SOURCE_DATE_EPOCH=EPOCH,
               MPLCONFIGDIR=str(temp/'mpl'),TZ='UTC')
    def run(*cmd,tag=None):
        t=time.monotonic()
        out=subprocess.run(list(map(str,cmd)),cwd=temp,env=env,text=True,stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT)
        if out.returncode:
            print(out.stdout[-3800:],flush=True)
            raise RuntimeError('failed '+(tag or str(cmd[0])))
        print(f'PASS {tag or cmd[0]} ({time.monotonic()-t:.2f}s)',flush=True)
        if o.verbose:
            print(out.stdout.rstrip(),flush=True)
        return out.stdout
    def py(name,*args,exe=None):
        return run(exe or sys.executable,'-B' if exe else '-SB',name+'.py',*args,tag=name)
    for name in ('code','verification','formal','figs','companion'):
        for src in (BASE/name).iterdir():
            if not src.is_file() or src.name.startswith('.'):
                continue
            if name=='figs' and src.suffix in ('.pdf','.svg') and o.figures:
                continue
            duplicate(src,temp/name/src.name)
    if o.self_test:
        py('verification/small')
        py('verification/synthetic')
        if o.lean:
            py('verification/lean',o.lean.resolve(strict=True))
        print('Synthetic checks only. No empirical result was computed.',flush=True)
        return
    for folder in ('inputs','results','certificates'):
        (temp/folder).mkdir()
    def check(relative):
        path=temp/relative
        digest=expected[relative]
        if not path.is_file() or sha(path)!=digest:
            raise RuntimeError('Generated file differs from the reference: '+relative)
    entries=[r.split('  ',1) for r in (BASE/'EXPECTED.sha256').read_text().splitlines()]
    expected={k:v for v,k in entries}
    assert len(entries)==len(expected)
    sources=[p.resolve(strict=True) for p in o.pdf]
    if tuple(sha(p) for p in sources)!=INPUTS:
        raise ValueError('Expected the exact two v1 PDF files, main paper first')
    reader=o.reader or sys.executable
    py('verification/images',*sources,exe=reader)
    py('code/primary',sources[0],'reader1',exe=reader)
    duplicate(temp/'reader1/ranks.csv',temp/'inputs/reference.csv')
    py('code/reread',sources[0],'inputs/second.csv',exe=reader)
    py('code/vertical_read',sources[0],'inputs/extra.csv',exe=reader)
    py('code/alternative_read',sources[1],'inputs/alternate.csv',exe=reader)
    for f in (temp/'inputs').iterdir():
        check('inputs/'+f.name)
    print('PASS source PDFs, decoded S1, three readings and eight marker checks',flush=True)
    duplicate(BASE/'fixtures/equal.csv',temp/'certificates/equal.csv')
    py('code/analysis')
    for module in ('shuffle','median_test','calendar_check','reversal','joint_front',
                   'robustness','horizons','linkage','ledgers','precision','design',
                   'expanded','balance','common_scalar','hidden','comparison','sign_stress',
                   'calendar_facts','threshold_checks','two','vertical','symbols','compare_reads',
                   'short_proof','only_maturers','tie_cost'):
        py('code/'+module)
    if o.all_cuts:
        py('code/negative_days')
    else:
        py('verification/write_negative')
    for module in ('tables','medians_main','paper_rows','level_rows'):
        py('code/'+module,'.')
    for name in ROWS:
        check(name+'.tex')
    print('PASS',len(ROWS),'table row files',flush=True)
    for module in ('certify','small','second_test','tail_controls','visit_enum','hidden_check',
                   'adversary','daily','balance_check','sign_check','two_check','extra_check','short_check','release_check','timing','tie_check'):
        py('verification/'+module)
    products={p.relative_to(temp).as_posix() for name in ('inputs','results','certificates')
              for p in (temp/name).iterdir() if p.is_file()}
    actual={k for k in expected if k.startswith(('inputs/','results/','certificates/'))}
    if products!=actual:
        raise RuntimeError(('Result catalog mismatch',sorted(products^actual)))
    for rel in sorted(products):
        check(rel)
    print('PASS',len(products),'input and result products including the supplied equality witness',flush=True)
    py('companion/build','guide-ru.html')
    check('guide-ru.html')
    print('PASS regenerated guide',flush=True)
    if o.r:
        for name in ('external','visits'):
            run(o.r,'--vanilla','verification/'+name+'.R',tag='R '+name)
    if o.lean:
        py('verification/lean',o.lean.resolve(strict=True))
    if o.figures:
        py('figs/plots',exe=o.figures)
        for f in ('horizons','visits','stress'):
            for ext in ('pdf','svg'):
                rel='figs/'+f+'.'+ext
                check(rel)
        print('PASS figures, PDF and SVG',flush=True)
    if o.typeset:
        for src in (BASE/'paper').glob('*.tex'):
            if src.stem not in ROWS:
                duplicate(src,temp/src.name)
        run(o.typeset,'--untrusted','-C','--keep-logs','paper.tex',tag='Tectonic, cached bundle')
        log=(temp/'paper.log').read_text(errors='replace')
        assert not any(s in log for s in ('Overfull','LaTeX Warning','undefined references'))
        check('paper.pdf')
        print('PASS identical manuscript PDF',flush=True)

    if o.out:
        out=o.out.resolve()
        out.mkdir(exist_ok=False)
        for key in sorted(products|{name+'.tex' for name in ROWS}|{'guide-ru.html'}):
            duplicate(temp/key,out/key)
        if o.typeset:
            duplicate(temp/'paper.pdf',out/'paper.pdf')
        if o.figures:
            for f in (temp/'figs').glob('*.*'):
                if f.suffix in ('.pdf','.svg'):
                    duplicate(f,out/'figs'/f.name)
        print('PASS exported requested products to a new directory',flush=True)

def main():
    if not __debug__ or sys.version_info<(3,11):
        raise SystemExit('Requires Python 3.11+ with assertions enabled')
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--self-test',action='store_true',help='No data, synthetic checks only')
    ap.add_argument('--out',type=Path,help='Optional new directory for verified generated files')
    ap.add_argument('--all-cuts',action='store_true',help='Use graph cuts for the three extra age profiles, slower')
    ap.add_argument('--pdf',nargs=2,type=Path,metavar=('MAIN','SUPPLEMENT'))
    ap.add_argument('--reader',type=Path,help='Python with Pillow, NumPy and pypdf')
    ap.add_argument('--figures',type=Path,help='Python with the original figure environment')
    ap.add_argument('--typeset',type=Path,help='Local Tectonic executable with populated cache')
    ap.add_argument('--r',type=Path,help='Path to Rscript')
    ap.add_argument('--lean',type=Path,help='Root of a local Lean 4.37.1 SDK')
    ap.add_argument('--verbose',action='store_true')
    ap.add_argument('--integrity-only',action='store_true')
    o=ap.parse_args()
    if sum((bool(o.pdf),o.self_test,o.integrity_only))!=1:
        ap.error('Choose exactly one of --self-test, --integrity-only or --pdf MAIN SUPPLEMENT')
    if not o.pdf and any((o.reader,o.figures,o.typeset,o.r,o.all_cuts,o.out)):
        ap.error('The selected options need --pdf MAIN SUPPLEMENT')
    if o.integrity_only and o.lean:
        ap.error('Use --self-test --lean SDK for the Lean check')
    if o.out and (o.out.exists() or o.out.is_symlink() or not o.out.parent.is_dir()
                  or o.out.resolve().is_relative_to(BASE)):
        ap.error('--out must be a new directory outside the source tree with an existing parent')
    for key in ('reader','figures','typeset','r'):
        if getattr(o,key):
            setattr(o,key,getattr(o,key).absolute())
    start=time.monotonic()
    manifest()
    if o.integrity_only:
        if not (BASE/'MANIFEST.sha256').exists():
            raise SystemExit('Need MANIFEST.sha256 for integrity-only')
        return
    with tempfile.TemporaryDirectory(prefix='stage-review-') as root:
        replay(Path(root),o)
    print(f'PASS offline replay in {time.monotonic()-start:.2f}s',flush=True)

if __name__=='__main__':
    main()
