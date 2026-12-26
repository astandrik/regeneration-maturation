"""Check the theorem signatures and replay five local Lean modules without caches."""
from pathlib import Path
import os, re, subprocess, sys, tempfile, hashlib

FORMAL = Path(__file__).resolve().parents[1]/'formal'
SPECS = [
    ('Visit','Check','StageCheck',
     'quantiles shifted simultaneous threshold sameDeath sameTransition eitherClock incompatible',
     '6ad5b646d2bd56c1811da57827e776b4dea0ecf676ea562f2438eeaff91a9951'),
    ('Design','CheckDesign','Design',
     'commonCenter fixedClock keepOpen costEquivalence',
     'e70a1978c98dd48ae58a1be5c47a65d021ed58a881bcc6e7a9a75fdcab4e2fd8'),
    ('Balance','CheckBalance','Balance','robust lagDiff',
     '8a1c6c5e90376a2643cb7e2eded7d21c4fe8b734708e25df776fbcba22897db0'),
    ('Ranks','CheckRanks','Ranks','corners bound missing',
     'b2831fda79c5bf9b6a37bd968c1dfdfb1a36b9b364b9550c6bb8ecc773b934e9'),
    ('Early','CheckEarly','Early','longRecord anyPhase',
     '0b2c6f177a5744c42c5f724df616ba09d7683cf0f15a3ef61be3c970014cc201')
]

def run(sdk):
    lean,checker = (sdk/'bin'/name for name in ('lean','leanchecker'))
    with tempfile.TemporaryDirectory() as temp:
        env = dict(os.environ, LEAN_PATH=temp, LEAN_SYSROOT=str(sdk), LEAN_NUM_THREADS='1')
        def check(*args):
            p=subprocess.run(args,cwd=FORMAL,env=env,text=True,capture_output=True)
            out=p.stdout+p.stderr
            if p.returncode or re.search('warning:|error:|sorryAx|PANIC',out):
                raise RuntimeError(out)
            return out
        assert 'version 4.37.1,' in check(lean,'--version')
        for module,contract,namespace,names,digest in SPECS:
            script=FORMAL/(contract+'.lean')
            assert hashlib.sha256(script.read_bytes()).hexdigest()==digest
            check(lean,'-j1','-o',Path(temp)/(module+'.olean'),module+'.lean')
            log=check(lean,'-j1',script)
            seen=set()
            for name,ax in re.findall("'"+namespace+r"\.(\w+)' depends on axioms:\s*\[([^\]]+)\]",log):
                assert set(v.strip() for v in ax.split(',')) <= {'propext','Classical.choice','Quot.sound'}
                seen.add(name)
            seen.update(re.findall("'"+namespace+r"\.(\w+)' does not depend on any axioms",log))
            assert seen==set(names.split()),(seen,names)
            assert 'replaying '+module+' with --fresh' in check(checker,'--fresh','--verbose',module)
            print('PASS fresh kernel replay and statement checks',module,len(seen),flush=True)

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('Use python3 -B verification/lean.py PATH_TO_LEAN_4.37.1')
    run(Path(sys.argv[1]).resolve(strict=True))
