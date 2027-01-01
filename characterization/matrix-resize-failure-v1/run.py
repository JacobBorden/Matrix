#!/usr/bin/env python3
"""Characterize immutable legacy matrix-wide resize failure paths in separate executables."""
import argparse,hashlib,json,os,re,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parent
legacy=root.parent/'multiplication-v1'
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args()
out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
sources=json.loads((legacy/'sources.json').read_text())
for s in sources:
    owner='neuro' if s['repository']=='Neuro-Net-DLL' else 'bitmap'
    file=legacy/'legacy'/owner/s['path']
    if hashlib.sha256(file.read_bytes()).hexdigest()!=s['sha256']:sys.exit('Source hash mismatch: '+str(file))
results=[]
def run(label,cmd,tests=False):
    proc=subprocess.run(cmd,cwd=root.parents[1],capture_output=True,text=True,timeout=90,env={**os.environ,'OMP_NUM_THREADS':'2'})
    log=out/(label+'.log');log.write_text(proc.stdout+proc.stderr)
    entry=dict(label=label,command=cmd,exit_code=proc.returncode,log=str(log))
    if tests:
        m=re.search(r'RESULT passed=(\d+) failed=(\d+)',proc.stdout)
        entry.update(passed=int(m[1]) if m else 0,failed=int(m[2]) if m else None)
    results.append(entry);print(label,entry['exit_code'],entry.get('passed',''))
    return proc.returncode
run('compiler',['g++','--version']);run('platform',['uname','-a'])
for owner,std,header in [('neuro','c++17','src/math/matrix.h'),('bitmap','c++20','src/matrix/matrix.h')]:
    for mode,flags in [('debug',['-O0','-g']),('release',['-O2','-DNDEBUG']),('sanitized',['-O1','-g','-fsanitize=address,undefined','-fno-sanitize-recover=all','-fno-omit-frame-pointer'])]:
        exe=out/(owner+'-'+mode)
        cmd=['g++','-std='+std,'-Wall','-Wextra','-Wno-unknown-pragmas','-ffp-contract=off']+flags
        if owner=='neuro':cmd+=['-DNEURO=1']
        cmd+=['-DLEGACY_HEADER="'+str(legacy/'legacy'/owner/header)+'"',str(root/'matrix_resize_failure.cpp'),'-o',str(exe)]
        if run(owner+'-'+mode+'-build',cmd)==0:run(owner+'-'+mode+'-tests',[str(exe)],True)
# Growth and shrink each cover direct and staged row faults plus three table faults.
shrink_checks = 5 * 19 + 19 * 15 + 3 * 18
# Equal dimensions cover one direct table fault, the staged no-op and
# short-row control. Only Bitmap rebuilds the rows (14 direct faults).
# Four empty shapes, direct and adapted. Bitmap also has a table
# failure before clearing each positive-row target on both paths.
empty_checks = 4 * 2 * 9
empty_table_checks = 2 * 2 * 7
# Growing two zero-width rows hits three table sites across both paths,
# plus two buffer allocations and six constructors on each path.
zero_width_checks = (3 + 2 * (2 + 6)) * 12
common = zero_width_checks + shrink_checks + 18 + 11 + empty_checks + 1
expected = {'neuro': 24 * 19 + 38 * 15 + 3 * 18 + common,
            'bitmap': (41 + 14) * 19 + 55 * 15 + 3 * 18 + common + empty_table_checks}
summary=dict(sources=sources,results=results,expected_groups_per_execution=expected,expected_executions=6)
(out/'results.json').write_text(json.dumps(summary,indent=2)+'\n')
bad=any(r['exit_code']!=0 or ('passed' in r and (r['passed']!=expected[r['label'].split('-')[0]] or r['failed']!=0)) for r in results)
if sum('passed' in r for r in results)!=6:bad=True
sys.exit(1 if bad else 0)
