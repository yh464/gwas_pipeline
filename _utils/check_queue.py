#!/usr/bin/env python3
'''
Author: Yuankai He
Correspondence: yh464@cam.ac.uk
Version 1: 2025-06-17

A quick tool to check the SLURM queue
'''

import os
from subprocess import check_output
from collections import Counter

def parse_entry(line):
  line = line.strip().split()
  if line[0] == '': line = line[1:]
  
  # number of jobs
  jobid = line[0]
  if jobid.find('[') == -1: njobs = 1
  else:
    array = jobid[jobid.find('[')+1:].replace(']','')
    array = array.split(',')
    njobs = 0
    for x in array:
      if x.find('-') == -1: njobs += 1
      else: 
        try:
          last_job = int(x.split('-')[1].split('%')[0])
          first_job = int(x.split('-')[0].split('%')[0])
          njobs += last_job - first_job + 1
        except: 
          print('Error parsing job array: ' + ' '.join(line))
          n_jobs += 1

  arrayid = jobid.split('_')[0]

  # crsid
  userid = line[3]
  # number of nodes
  ncpus = int(line[6])
  nnodes = int(line[7])
  # running or not
  # running = (line[5] != '0:00')
  return userid, njobs, ncpus*njobs, nnodes*njobs, arrayid

def partition_info(partition):
  # get queue info
  squeue = check_output(['squeue','-p', partition, '-o', '%.100i %.9P %.40j %.8u %.2t %.3c %.3C %.4D %.8M %R']).decode().splitlines()
  jobs = Counter(); cpus = Counter(); nodes = Counter(); arrays = dict()
  for line in squeue[1:]:
    uid, j, ncpu, nnodes, aid = parse_entry(line)
    jobs.update({uid: j}); cpus.update({uid: ncpu}); nodes.update({uid: nnodes})
    if uid in arrays.keys(): 
      if not aid in arrays[uid]: arrays[uid].append(aid)
    else: arrays[uid] = [aid]
  for uid in arrays.keys(): arrays[uid] = len(arrays[uid])
  arrays = Counter(arrays)

  sinfo = check_output(['sinfo','-p', partition]).decode().splitlines()
  up = 0; down = 0; idle = 0
  for line in sinfo[1:]:
    line = line.split()
    if line[4] in ['mix','alloc','idle']: up += int(line[3])
    else: down += int(line[3])
    if line[4] == 'idle': idle += int(line[3])
  
  print('#' * 100)
  print(f'Partition: {partition:15}Idle: {idle!s:6}Available: {up!s:6}Down: {down}')
  print(f'Total jobs: {jobs.total()} in {arrays.total()} arrays    Total CPUs: {cpus.total()}    Total Nodes: {nodes.total()}')
  print('Top users:')
  print('User           Jobs   / arrays CPUs   / Nodes')
  for uid, _ in cpus.most_common(5):
    print(f'{uid:15}{jobs[uid]!s:7}/ {arrays[uid]!s:7}{cpus[uid]!s:7}/ {nodes[uid]!s:7}')
  print('#'*100)
  return up, down, idle, jobs.total(), cpus.total(), nodes.total(), arrays.total(), len(jobs.keys())

info_table = ['Partition      Idle  Avail Down  Users Jobs   / arrays CPUs   / Nodes']
for partition in ['cclake','cclake-himem','sapphire','icelake','icelake-himem','desktop']:
  up, down, idle, jobs, cpus, nodes, arrays, users = partition_info(partition)
  info_table.append(f'{partition:15}{idle!s:6}{up!s:6}{down!s:6}{users!s:6}{jobs!s:7}/ {arrays!s:7}{cpus!s:7}/ {nodes!s:7}')
for x in info_table: print(x)