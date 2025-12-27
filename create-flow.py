#!/usr/bin/env python3

import sys
import random

if (len(sys.argv) != 5):
        print("Usage: python3 create-flow_network.py [num-vertices] [num-edges] [max_weight] [file-name]",file=sys.stderr)
        exit(1)

n = int(sys.argv[1])
m = int(sys.argv[2])
w = int(sys.argv[3])
fileName = sys.argv[4]

if m > (n*(n-1))//2:
	print("Invalid number of edges: too many edges", file=sys.stderr)
	exit(1)

if m < n:
	print("Invalid number of edges : not enough edges", file=sys.stderr)
	exit(1)

edges = set()

inverted = False
if m > (n*(n-1))/4:
	inverted = True
	m = (n*(n-1))//2 - m
	edges = {(i,i) for i in range(n)}


k = 0
while k < m:
	i = random.randrange(0,n)
	j = random.randrange(0,n)
	if i == j or (i, j) in edges or (j, i) in edges:
		continue
	else:
		edges |= {(i, j)}
		k+=1

adj = [[] for i in range(n)]
if inverted:
	m = (n*(n-1))//2 - m
	for i in range(n):
		for j in range(i):
			if (i,j) not in edges and (j,i) not in edges:
				b = random.randrange(0,2)
				weight = random.randrange(1,w+1)
				if b:
					adj[i] += [(j,weight)]
				else:
					adj[j] += [(i,weight)]
else:
	for (i,j) in edges:
		weight = random.randrange(1,w+1)
		adj[i] += [(j,weight)]

with open(fileName, 'w') as f:
	s,t=0,0
	while s == t:
		s = random.randrange(0,n)
		t = random.randrange(0,n)
	print(f'{n} {m} {s} {t}', file=f)
	for i in range(n):
		print('{} {}'.format(len(adj[i]), " ".join(["("+str(j)+","+str(w)+")" for j,w in adj[i]])), file=f)

print(f"A graph with {n} vertices and {m} edges is written into the file {fileName}")
