"""Increment the level version and log the change. Usage: python bump_version.py "what changed" [major|minor|patch]  (default patch). Run from scripts/."""
import sys,datetime,json
V='../build/VERSION';C='../build/CHANGELOG.md'
v=[int(x) for x in open(V).read().strip().split('.')];kind=sys.argv[2] if len(sys.argv)>2 else 'patch'
if kind=='major':v=[v[0]+1,0,0]
elif kind=='minor':v=[v[0],v[1]+1,0]
else:v[2]+=1
new='.'.join(map(str,v));open(V,'w').write(new+'\n')
old=open(C).read() if __import__('os').path.exists(C) else '# Changelog\n\n'
head,_,rest=old.partition('\n\n')
open(C,'w').write(head+'\n\n'+f'## {new} ({datetime.date.today()})\n- {sys.argv[1]}\n\n'+rest)
print(new)
