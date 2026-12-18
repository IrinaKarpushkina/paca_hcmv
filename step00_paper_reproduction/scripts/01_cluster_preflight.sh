#!/usr/bin/env bash
set -eu
# Everything worth knowing before the first job is submitted: who we are, the Lustre quota, the
# partitions and the QoS this account may use, the jobs already queued, and which interpreters and
# download tools exist on the node.
hostname
id
printf '\nLUSTRE QUOTA\n'
lfs quota -u "$USER" /l
printf '\nPROJECT PARENT\n'
ls -ld "/l/users/$USER"
printf '\nPARTITIONS\n'
sinfo -s
scontrol show partition cscc-cpu-p
printf '\nASSOCIATIONS\n'
sacctmgr -nP show assoc where user="$USER" format=Cluster,Account,Partition,QOS,DefaultQOS
printf '\nEXISTING USER JOBS\n'
squeue -u "$USER" -o '%.18i %.12P %.30j %.8T %.10M %.6D %R'
printf '\nAVAILABLE SOFTWARE\n'
ls -l /apps/local/conda_init.sh /apps/local/anaconda2023/conda_init.sh 2>/dev/null || true
command -v python3 Rscript conda curl wget || true
