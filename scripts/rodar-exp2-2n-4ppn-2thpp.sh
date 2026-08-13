#!/bin/bash
#SBATCH --job-name=trab2-exp2
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=2
#SBATCH --exclusive
#SBATCH --output=saida-slurm-exp2-2n-4ppn-2thpp.txt

echo "Experiencia 2: 2 nodos, 4 processos MPI por nodo, 2 threads por processo"
echo "Job ID             : $SLURM_JOB_ID"
echo "Node list          : $SLURM_JOB_NODELIST"
echo "Nodes              : $SLURM_JOB_NUM_NODES"
echo "Tasks              : $SLURM_NTASKS"
echo "Tasks per node     : 4"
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
lstopo lstopo-exp2-2n-4ppn-2thpp.pdf || true
echo

echo "=== Execucao ==="
mpirun -np $SLURM_NTASKS ./MPI+Pthreads-Multipartition 32000000 32000 512 2 10 -Verify