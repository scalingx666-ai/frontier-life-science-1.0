from prepare import *
import time
if __name__=='__main__':
 with (base/'batch.log').open('a',encoding='utf8') as log:
  p=subprocess.Popen([sys.executable,'-X','utf8','-u',str(base/'batch.py')],stdout=log,stderr=log)
  while p.poll() is None:
   try:p.wait(timeout=300)
   except subprocess.TimeoutExpired:subprocess.run([sys.executable,'-X','utf8',str(base/'report.py')],stdout=log,stderr=log)
  subprocess.run([sys.executable,'-X','utf8',str(base/'report.py')],stdout=log,stderr=log,check=True)
  sys.exit(p.returncode)
