#!/usr/bin/env python3
"""Retrying streaming downloader (figshare WAF intermittently returns 403)."""
import sys, time, requests, os

def fetch(url, dest, expected=None, tries=30):
    for attempt in range(tries):
        suffix = ('&' if '?' in url else '?') + 'r=' + str(attempt * 7919 + 13)
        ua = ['curl/8.0', 'Mozilla/5.0', 'python-requests/2.32'][attempt % 3]
        try:
            r = requests.get(url + suffix, headers={'User-Agent': ua}, timeout=(20, 300), stream=True)
            if r.status_code == 200:
                n = 0
                with open(dest, 'wb') as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk); n += len(chunk)
                if expected is None or n >= expected * 0.95:
                    print(f'OK {dest} {n} bytes (attempt {attempt+1})', flush=True)
                    return n
                print(f'  attempt {attempt+1}: short {n}/{expected}', file=sys.stderr, flush=True)
            else:
                print(f'  attempt {attempt+1}: HTTP {r.status_code}', file=sys.stderr, flush=True)
        except Exception as e:
            print(f'  attempt {attempt+1}: {e}', file=sys.stderr, flush=True)
        time.sleep(0.5)
    raise RuntimeError('failed: ' + url)

if __name__ == '__main__':
    fetch(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else None)
