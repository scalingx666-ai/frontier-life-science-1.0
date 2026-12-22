import requests,time
qs=['omeprazole histamine acid secretion','omeprazole aminopyrine','omeprazole parietal cell pH','omeprazole H+/K+-ATPase inhibition','omeprazole gastric acid dataset','omeprazole intragastric pH raw','ATP4A gastric acid secretion']
for q in qs:
 try:
  r=requests.post('https://api.figshare.com/v2/articles/search',json={'search_for':q,'limit':20},timeout=30)
  print('\n###',q,r.status_code)
  for x in r.json():print(x.get('id'),x.get('title'))
 except Exception as e:print('err',e)
 time.sleep(1)
