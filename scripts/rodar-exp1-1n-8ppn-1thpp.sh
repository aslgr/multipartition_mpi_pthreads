#!/bin/bash
#SBATCH --job-name=trab2-exp1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --output=saida-slurm-exp1-1n-8ppn-1thpp.txt

echo "Experiencia 1: 1 nodo, 8 processos MPI por nodo, 1 thread por processo"
echo "Job ID             : $SLURM_JOB_ID"
echo "Node list          : $SLURM_JOB_NODELIST"
echo "Nodes              : $SLURM_JOB_NUM_NODES"
echo "Tasks              : $SLURM_NTASKS"
echo "Tasks per node     : 8"
echo "CPUs per task      : $SLURM_CPUS_PER_TASK"
echo "Working directory  : $(pwd)"
echo "Date               : $(date)"
echo

echo "=== Hosts alocados ==="
scontrol show hostnames "$SLURM_JOB_NODELIST"
echo

echo "=== lscpu ==="
lscpu
echo

echo "=== lstopo ==="
lstopo lstopo-exp1-1n-8ppn-1thpp.pdf || true
echo

echo "=== Execucao ==="
mpirun -np $SLURM_NTASKS ./MPI+Pthreads-Multipartition 32000000 32000 512 1 10 -Verify