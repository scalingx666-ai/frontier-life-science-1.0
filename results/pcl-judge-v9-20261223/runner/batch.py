from prepare import *
import os,time,requests,concurrent.futures,traceback
models={'kimi':'Kimi-K3.1-Pro','glm':'GLM-5.3'}
def dest(j,x):return base/'runs'/j/x['agent']/x['task'][:2]
def score(j,x):
 d=dest(j,x)
 if (d/'done.json').exists():return
 model=models[j]
 tests=root/x['task']/'tests'
 app=base/'inputs'/x['agent']/x['task'][:2]
 assert digest(tests/'knowledge_reference.md')==x['reference_sha256']
 assert json.loads((app.parent/(app.name+'.json')).read_bytes())=={p.relative_to(app).as_posix():digest(p) for p in app.rglob('*') if p.is_file()}
 for attempt in range(3):
  out=d/str(time.time_ns())
  out.mkdir(parents=True)
  cmd=['docker','run','--rm','-i','--network','none','--cap-drop=ALL','--security-opt=no-new-privileges','--memory=1400m','--pids-limit=96','-e','JUDGE_MODEL='+model,'-v',str(app)+':/app:ro','-v',str(tests)+':/tests:ro','-v',str(out)+':/logs','-v',str(base/'relay.py')+':/relay.py:ro','fls-pcl-v9:015','python','/relay.py']
  try:
   with (out/'run.log').open('ab') as log,subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=log) as p,requests.Session() as session:
    for line in p.stdout:
     body=json.loads(line)
     assert body['model']==model
     t=time.time()
     try:
      r=session.post('https://llmapi.pcl.ac.cn/v1/chat/completions',headers={'Authorization':'Bearer '+os.environ['PCL_API_KEY']},json=body,timeout=(15,300),allow_redirects=False)
      code,data=r.status_code,r.content.decode()
     except requests.RequestException as e:code,data=503,type(e).__name__
     with (out/'calls.jsonl').open('a') as fp:print(json.dumps(dict(status=code,seconds=round(time.time()-t,2),size=len(data),error=None if code==200 else 'request failed')),file=fp)
     p.stdin.write((json.dumps([code,data])+'\n').encode())
     p.stdin.flush()
    assert p.wait()==0,'container failed'
   v=json.loads((out/'verifier/score_breakdown.json').read_bytes())
   q=v['judge']
   assert v['reward_version']=='v9' and v['judge_reference_sha256']==x['reference_sha256'] and v['model']==model and not v['judge_error']
   if x['critical_failed']=='True':assert v['reward']==0 and q['skipped']
   else:assert q['blinded'] and q['reference_sha256']==x['reference_sha256'] and q['protocol_version']=='v9' and q['samples_returned']==1 and q['prompt_sha256']
   (d/'done.tmp').write_text(json.dumps(dict(attempt=out.name,trial=x['trial'],judge=model,reward=v['reward'])))
   (d/'done.tmp').replace(d/'done.json')
   print('done',j,x['agent'],x['task'][:2],v['reward'],flush=True)
   return
  except Exception:
   traceback.print_exc()
   if 'pilot' in sys.argv:raise
   time.sleep(15*(attempt+1))
 raise RuntimeError(str(d))
if __name__=='__main__':
 assert (base/'ready').read_text()==sha and os.environ['PCL_API_KEY']
 jobs=[(j,x) for x in rows() for j in models]
 if 'pilot' in sys.argv:jobs=jobs[:2]
 else:assert all((dest(j,x)/'done.json').exists() for j,x in jobs[:2])
 with concurrent.futures.ThreadPoolExecutor(10) as pool:
  futures=[pool.submit(score,*job) for job in jobs]
  for f in concurrent.futures.as_completed(futures):
   if f.exception():print('ERROR',f.exception(),flush=True)
 assert all((dest(j,x)/'done.json').exists() for j,x in jobs)
