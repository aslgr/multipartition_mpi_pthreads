#!/bin/bash
#SBATCH --job-name=trab2-exp3
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=2
#SBATCH --cpus-per-task=4
#SBATCH --exclusive
#SBATCH --output=saida-slurm-4n-2ppn-4thpp.txt

echo "Experiencia 3: 4 nodos, 2 processos MPI por nodo, 4 threads por processo"
echo "Job ID             : $SLURM_JOB_ID"
echo "Node list          : $SLURM_JOB_NODELIST"
echo "Nodes              : $SLURM_JOB_NUM_NODES"
echo "Tasks              : $SLURM_NTASKS"
echo "Tasks per node     : 2"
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
lstopo lstopo-exp3-4n-2ppn-4thpp.pdf || true
echo

echo "=== Execucao ==="
mpirun -np $SLURM_NTASKS ./MPI+Pthreads-Multipartition 32000000 32000 512 4 10 -Verify