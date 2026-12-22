import sys, re, html
s=open(sys.argv[1],encoding='utf-8',errors='ignore').read()
s=re.sub(r'<script.*?</script>|<style.*?</style>','',s,flags=re.S|re.I)
s=re.sub(r'</(p|div|tr|table|li|h[1-6]|dd|dt)>','\n',s,flags=re.I)
s=re.sub(r'</t[dh]>','\t',s,flags=re.I)
s=re.sub(r'<[^>]+>','',s)
s=html.unescape(s)
s=re.sub(r'[ \t]+',' ',s); s=re.sub(r'\n\s*\n+','\n',s)
open(sys.argv[2],'w').write(s)
