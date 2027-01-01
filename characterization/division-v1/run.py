#!/usr/bin/env python3
"""Characterize immutable legacy scalar division in separate executables."""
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
# Four checks per shape, precision, sign and boundary point. Neuro also
# exercises the proposed Bitmap adapter against the same boundary table.
threshold_checks = 4 * 4 * 2 * 2 * 3
baseline = 71 + 4 * 8
expected_checks = {'neuro': baseline + 2 * threshold_checks,
                   'bitmap': baseline + threshold_checks}
results=[]
def run(label,cmd,tests=False):
    proc=subprocess.run(cmd,cwd=root.parents[1],capture_output=True,text=True,timeout=90,env={**os.environ,'OMP_NUM_THREADS':'2'})
    log=out/(label+'.log');log.write_text(proc.stdout+proc.stderr)
    entry=dict(label=label,command=cmd,exit_code=proc.returncode,log=str(log))
    if tests:
        m=re.search(r'RESULT passed=(\d+) failed=(\d+)',proc.stdout)
        entry.update(passed=int(m[1]) if m else 0, failed=int(m[2]) if m else None,
                     stderr_bytes=len(proc.stderr.encode()))
    results.append(entry);print(label,entry['exit_code'],entry.get('passed',''))
    return proc.returncode
run('compiler',['g++','--version']);run('platform',['uname','-a'])
for owner,std,header in [('neuro','c++17','src/math/matrix.h'),('bitmap','c++20','src/matrix/matrix.h')]:
    for mode,flags in [('debug',['-O0','-g']),('release',['-O2','-DNDEBUG']),('sanitized',['-O1','-g','-fsanitize=address,undefined','-fno-omit-frame-pointer'])]:
        exe=out/(owner+'-'+mode)
        cmd=['g++','-std='+std,'-Wall','-Wextra','-Wno-unknown-pragmas','-ffp-contract=off']+flags
        if owner=='neuro':cmd+=['-DNEURO=1']
        cmd+=['-DLEGACY_HEADER="'+str(legacy/'legacy'/owner/header)+'"',str(root/'division.cpp'),'-o',str(exe)]
        if run(owner+'-'+mode+'-build',cmd)==0:run(owner+'-'+mode+'-tests',[str(exe)],True)
probes=[]
for owner,std,header in [('neuro','c++17','src/math/matrix.h'),('bitmap','c++20','src/matrix/matrix.h')]:
    exe=out/(owner+'-integer-zero-probe')
    cmd=['g++','-std='+std,'-O0','-g','-fsanitize=undefined','-fno-sanitize-recover=integer-divide-by-zero','-Wno-unknown-pragmas']
    if owner=='neuro':cmd+=['-DNEURO=1']
    cmd+=['-DLEGACY_HEADER="'+str(legacy/'legacy'/owner/header)+'"',str(root/'division.cpp'),'-o',str(exe)]
    if run(owner+'-probe-build',cmd)==0:
        for op in ['--integer-zero-copy','--integer-zero-assign']:
            proc=subprocess.run([str(exe),op],cwd=root.parents[1],capture_output=True,text=True,timeout=30)
            log=out/(owner+op+'.log');log.write_text(proc.stdout+proc.stderr)
            qualified=(proc.returncode!=0 and 'runtime error: division by zero' in proc.stderr) if owner=='neuro' else (proc.returncode==0 and 'INTEGER_ZERO_REJECTED' in proc.stdout and not proc.stderr)
            probes.append(dict(owner=owner,command=[str(exe),op],exit_code=proc.returncode,expected_diagnostic_rejection=owner=='neuro',qualified=qualified,log=str(log)))
            print(owner,op,proc.returncode,'qualified',qualified)
summary=dict(probes=probes,sources=sources,results=results,expected_groups_per_execution=expected_checks,expected_executions=6)
(out/'results.json').write_text(json.dumps(summary,indent=2)+'\n')
tests = [r for r in results if 'passed' in r]
bad = any(r['exit_code'] != 0 for r in results)
if len(tests) != summary['expected_executions'] or any(
    r['passed'] != expected_checks[r['label'].split('-')[0]] or r['failed'] != 0 or r['stderr_bytes'] != 0 for r in tests
):
    bad = True
if len(probes)!=4 or not all(p['qualified'] for p in probes):bad=True
sys.exit(1 if bad else 0)
