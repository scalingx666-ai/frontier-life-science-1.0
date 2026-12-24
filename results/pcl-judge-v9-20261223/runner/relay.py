import http.server,threading,sys,subprocess,json,os,shutil
from pathlib import Path
class Relay(http.server.BaseHTTPRequestHandler):
 def log_message(self,*args):pass
 def do_POST(self):
  assert self.path=='/v1/chat/completions'
  body=json.loads(self.rfile.read(int(self.headers['content-length'])))
  print(json.dumps(body),flush=True)
  code,data=json.loads(input())
  data=data.encode()
  self.send_response(code)
  self.send_header('Content-Type','text/event-stream' if body.get('stream') and code==200 else 'application/json')
  self.send_header('Content-Length',str(len(data)))
  self.end_headers()
  self.wfile.write(data)
srv=http.server.HTTPServer(('127.0.0.1',8765),Relay)
threading.Thread(target=srv.serve_forever,daemon=True).start()
os.environ.update(JUDGE_API_KEY='local-relay',JUDGE_BASE_URL='http://127.0.0.1:8765/v1',JUDGE_SAMPLES='1')
r=subprocess.run(['bash','/tests/test.sh'],stdin=subprocess.DEVNULL,stdout=sys.stderr)
for f in Path('/tmp/freehand-judge').glob('sample-*/*'):
 if f.name=='VERDICT.json' or f.name.endswith('.stderr.log'):shutil.copyfile(f,'/logs/'+f.name)
sys.exit(r.returncode)
