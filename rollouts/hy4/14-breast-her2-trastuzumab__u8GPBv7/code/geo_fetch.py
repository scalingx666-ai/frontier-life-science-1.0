import sys, time, requests
url, dest = sys.argv[1], sys.argv[2]
minsize = int(sys.argv[3]) if len(sys.argv) > 3 else 10000
for attempt in range(40):
    q = ('&' if '?' in url else '?') + 'r=' + str(attempt * 104729 + 7)
    try:
        r = requests.get(url + q, headers={'User-Agent': 'curl/8.0'}, timeout=120)
        if r.status_code == 200 and len(r.content) >= minsize and b'WWW Error Blocked' not in r.content[:3000] and b'<html' not in r.content[:200].lower():
            open(dest, 'wb').write(r.content)
            print('OK', dest, len(r.content), 'attempt', attempt + 1, flush=True)
            sys.exit(0)
        print('  attempt', attempt + 1, r.status_code, len(r.content), file=sys.stderr, flush=True)
    except Exception as e:
        print('  attempt', attempt + 1, e, file=sys.stderr, flush=True)
    time.sleep(0.3)
sys.exit(1)
