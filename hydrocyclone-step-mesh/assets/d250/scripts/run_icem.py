import time, os, subprocess, sys, argparse, json
from pathlib import Path
def wait_job(proc,folder,start_limit=120,run_limit=900):
    begin=time.monotonic()
    stage=''
    while True:
        elapsed=time.monotonic()-begin
        rc=proc.poll()
        steps=folder/'steps.log'
        if steps.exists():
            lines=steps.read_text(encoding='utf8',errors='replace').strip().splitlines()
            if lines and lines[-1]!=stage:
                stage=lines[-1]
                print(stage,flush=True)
        if (folder/'failed.flag').exists():
            raise RuntimeError('Tcl 回放失败，查看 steps.log 中 ERROR 及前一阶段')
        if (folder/'done.flag').exists():
            for name in ('candidate.blk','candidate.uns'):
                f=folder/name
                if not f.is_file() or not f.stat().st_size:
                    raise RuntimeError('收到完成标志但缺失 '+name)
            try: rc=proc.wait(timeout=30)
            except subprocess.TimeoutExpired: raise RuntimeError('文件已写出，但启动进程尚未结束。请检查 icem.log')
            if rc: raise RuntimeError(f'ICEM exit {rc} after mesh generation')
            return
        if rc and elapsed>3: raise RuntimeError(f'ICEM exit {rc}. 查看 icem.log')
        if not steps.exists() and elapsed>start_limit:
            raise RuntimeError('未收到 Tcl 启动标志。请查看 icem.log 或在空白 ICEM 回放 mesh.rpl')
        if elapsed>run_limit:
            raise RuntimeError('等待输出超时。未强制关闭 ICEM，请检查运行状态和 steps.log')
        time.sleep(.25)

def launch(app,folder):
    env=os.environ.copy()
    env['D250_APP']=str(app)
    env['D250_SCRIPT']=(folder/'batch.tcl').as_posix()
    cmd=[str(app),'-batch','-script',env['D250_SCRIPT']]
    if os.name=='nt' and app.suffix.lower() in ('.cmd','.bat'):
        (folder/'launch.cmd').write_bytes(b'@echo off\r\n"%D250_APP%" -batch -script "%D250_SCRIPT%"\r\n')
        cmd=[os.environ.get('COMSPEC','cmd.exe'),'/d','/v:off','/c','launch.cmd']
    with (folder/'icem.log').open('wb') as log:
        log.write((str(app)+' -batch -script '+env['D250_SCRIPT']+'\n').encode('utf8'))
        log.flush()
        proc=subprocess.Popen(cmd,cwd=folder,env=env,stdout=log,stderr=subprocess.STDOUT)
        wait_job(proc,folder)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('folder',type=Path)
    ap.add_argument('--icem',type=Path,required=True)
    ap.add_argument('--min-j',type=float,default=.339236)
    ap.add_argument('--max-bad',type=int,default=8)
    ap.add_argument('--tol',type=float,default=.03)
    args=ap.parse_args()
    d=args.folder.resolve()
    if not args.icem.is_file():ap.error('ICEM launcher missing')
    if not d.as_posix().isascii() or any(x in str(d) for x in '{}\n\r'):ap.error('Use an ASCII directory')
    if any((d/x).exists() for x in ('done.flag','failed.flag','candidate.blk','candidate.uns','batch.tcl','quality')):ap.error('Use a fresh output folder')
    if (d/'mesh.tcl').read_text()!=(Path(__file__).resolve().parents[1]/'assets'/'mesh.tcl').read_text():ap.error('Unexpected Tcl')
    target=json.loads((d/'plan.json').read_text())['target']
    (d/'batch.tcl').write_text('if {[catch {source {'+(d/'mesh.tcl').as_posix()+'}} msg]} {puts stderr $msg; exit 1}\nexit 0\n',encoding='ascii')
    launch(args.icem.resolve(),d)
    subprocess.run([sys.executable,str(Path(__file__).with_name('evaluate.py')),str(d/'candidate.uns'),str(d/'quality'),'--target',str(target),'--min-j',str(args.min_j),'--max-bad',str(args.max_bad),'--tol',str(args.tol)],check=True)
