from pathlib import Path
import sys,zipfile,hashlib,csv,json,shutil,subprocess
base=Path(__file__).resolve().parent
root=base/'source'
sha='0963c5f715a8db5b58790add426f3721bdf54304'
res=root/'results/deepseek-judge-v9-20261223'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows():return list(csv.DictReader((res/'scores.csv').open(encoding='utf8')))
if __name__=='__main__':
 with zipfile.ZipFile(base.parent/'fls-0963c5f.zip') as z:
  assert z.comment.decode()==sha,z.comment
  for f in z.infolist():
   if f.is_dir():continue
   top,rel=f.filename.split('/',1)
   assert top.endswith(sha)
   if not (rel.startswith(('bench/','docs/FLS_33','rollouts/','results/verify_v9/','results/deepseek-judge-v9-20261223/')) or rel[:2].isdigit()):continue
   p=root/rel
   assert p.resolve().is_relative_to(root) and f.external_attr>>28!=10
   p.parent.mkdir(exist_ok=True,parents=True)
   p.write_bytes(z.read(f))
 rr=rows()
 assert len(rr)==len({(x['agent'],x['task']) for x in rr})==330
 subprocess.run([sys.executable,'-X','utf8',str(res/'check_results.py')],cwd=root,check=True)
 for x in rr:
  tests=root/x['task']/'tests'
  assert digest(tests/'knowledge_reference.md')==x['reference_sha256']
  for name in ['freehand_judge.py','reward.py','gates.py']:
   assert digest(tests/'verify'/name)==digest(root/'results/verify_v9'/name),name
  src=root/'rollouts'/x['agent']/x['trial']
  app=base/'inputs'/x['agent']/x['task'][:2]
  (app/'analysis').mkdir(parents=True,exist_ok=True)
  (app/'proof').mkdir(exist_ok=True)
  for name in ['report.md','trajectory.json']:
   if (src/name).exists():shutil.copyfile(src/name,app/'proof'/name)
  if (src/'code').exists():shutil.copytree(src/'code',app/'analysis',dirs_exist_ok=True)
  assert (app/'proof/trajectory.json').stat().st_size
  assert (app/'proof/report.md').is_file()==(x['critical_failed']=='False')
  manifest={p.relative_to(app).as_posix():digest(p) for p in app.rglob('*') if p.is_file()}
  (app.parent/(app.name+'.json')).write_text(json.dumps(manifest,sort_keys=True))
 (base/'ready').write_text(sha)
 print('ready',len(rr))
