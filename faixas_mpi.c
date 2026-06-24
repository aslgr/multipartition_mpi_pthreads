#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <pthread.h>
#include <mpi.h>

#include "chrono.c"

#define MAX_THREADS 64

static long long nTotalElements = 0;
static int ultima_verificacao_local_ok = 1;
static int corretude_global_acumulada = 1;

static pthread_t tear_threads[MAX_THREADS];
static int tear_ids[MAX_THREADS];

static pthread_barrier_t tear_barrier;

static int tear_ready = 0;
static int tear_nthreads = 0;
static int tear_nbins = 0;

static const long long *tear_input = NULL;
static long long *tear_output = NULL;
static const long long *tear_limits = NULL;
static long long *tear_pos = NULL;
static long long tear_nelements = 0;

static long long *tear_counts = NULL;
static long long *tear_offsets = NULL;

// -------------------- Preenchimento do cache --------------------

void evict_cache(char *buffer, size_t size) {

    for (size_t i = 0; i < size; i++)
        buffer[i]++;
}

// -------------------- Construçao dos limites --------------------

int compare_ll(const void *a, const void *b) {

    long long x = *(const long long*)a;
    long long y = *(const long long*)b;
    return (x > y) - (x < y);
}

// ---

static void monta_limites_por_pivos(long long *todos_pivos, int npivots, 
                                    int nbins, long long *limits)
{
    qsort(todos_pivos, npivots, sizeof(long long), compare_ll);

    limits[0] = LLONG_MIN;
    limits[nbins] = LLONG_MAX;

    for (int k = 1; k < nbins; k++)
    {
        int idx = (k * npivots) / nbins;

        if (idx >= npivots)
            idx = npivots - 1;

        limits[k] = todos_pivos[idx];
    }

    // evita limites repetidos
    
    for (int k = 1; k < nbins; k++) 
    {
        if (limits[k] <= limits[k - 1]) {
            if (limits[k - 1] < LLONG_MAX - 1)
                limits[k] = limits[k - 1] + 1;
            else
                limits[k] = limits[k - 1];
        }
    }
}

// ----------------------- Escolha dos pivos ----------------------

static inline unsigned long long rand63(void) 
{
    return ((unsigned long long)(unsigned)rand())
         | ((unsigned long long)(unsigned)rand() << 21)
         | ((unsigned long long)(unsigned)rand() << 42);
}

// ---

static void escolhe_pivos_locais(const long long *input, long long nlocal,
                                 long long *pivos_local, int npivos_local)
{
    long long stride = nlocal / npivos_local;

    if (stride <= 0)
        stride = 1;

    for (int i = 0; i < npivos_local; i++)
    {
        long long jitter = (long long)(rand63() % (unsigned long long)stride);
        long long idx = (long long)i * stride + jitter;

        if (idx >= nlocal)
            idx = nlocal - 1;

        pivos_local[i] = input[idx];
    }
}

// ------------ Geracao de valores long long aleatorios -----------

static inline long long rand64(void) {

    union {
        unsigned long long u;
        long long s;
    } x;

    x.u = ((unsigned long long)(unsigned)rand() << 49)
        | ((unsigned long long)(unsigned)rand() << 34)
        | ((unsigned long long)(unsigned)rand() << 19)
        | ((unsigned long long)(unsigned)rand() << 4)
        | ((unsigned long long)(unsigned)rand() & 0xF);

    return x.s;
}

// ------------- Funcoes auxiliares do particionamento ------------

static inline long long matriz_idx(int tid, int bin, int nbins)
{
    return ((long long)tid * nbins) + bin;
}

// ---

int find_bin(long long value, const long long *limits, int nbins) {

    int left = 0, right = nbins;

    while (left < right)
    {
        int mid = (left + right) / 2;

        if (value < limits[mid])
            right = mid;
        else
            left = mid + 1;
    }

    int bin = left - 1;
    if (bin < 0) bin = 0;
    if (bin >= nbins) bin = nbins - 1;

    return bin;
}

// ---

static void intervalo_do_trabalhador(int tid, int nthreads, long long nelements,
                                     long long *ini, long long *fim)
{
    long long base = nelements / nthreads;
    long long resto = nelements % nthreads;

    if (tid < resto) {
        *ini = tid * (base + 1);
        *fim = *ini + base + 1;
    } else {
        *ini = resto * (base + 1) + (tid - resto) * base;
        *fim = *ini + base;
    }
}

// ----------- Multiparticionamento com pool de threads -----------

static void *tear_worker(void *ptr)
{
    int tid = *((int *)ptr);

    while (1)
    {
        pthread_barrier_wait(&tear_barrier);

        long long ini, fim;

        intervalo_do_trabalhador(tid, tear_nthreads, tear_nelements, &ini, &fim);

        long long *minhas_contagens = tear_counts + matriz_idx(tid, 0, tear_nbins);

        for (int b = 0; b < tear_nbins; b++)
            minhas_contagens[b] = 0;

        // conta quantos elementos da thread caem em cada faixa

        for (long long i = ini; i < fim; i++) 
        {
            int b = find_bin(tear_input[i], tear_limits, tear_nbins);
            minhas_contagens[b]++;
        }

        pthread_barrier_wait(&tear_barrier);

        // thread 0 monta Pos e calcula offsets privados de escrita

        if (tid == 0) {
            long long acumulado = 0;

            for (int b = 0; b < tear_nbins; b++)
            {
                tear_pos[b] = acumulado;

                long long total_bin = 0;

                for (int t = 0; t < tear_nthreads; t++)
                    total_bin += tear_counts[matriz_idx(t, b, tear_nbins)];

                acumulado += total_bin;
            }

            for (int b = 0; b < tear_nbins; b++)
            {
                long long cursor = tear_pos[b];

                for (int t = 0; t < tear_nthreads; t++)
                {
                    tear_offsets[matriz_idx(t, b, tear_nbins)] = cursor;
                    cursor += tear_counts[matriz_idx(t, b, tear_nbins)];
                }
            }
        }

        pthread_barrier_wait(&tear_barrier);

        // escreve no Output ja particionado

        long long *meus_offsets = tear_offsets + matriz_idx(tid, 0, tear_nbins);

        for (long long i = ini; i < fim; i++)
        {
            long long v = tear_input[i];
            int b = find_bin(v, tear_limits, tear_nbins);

            long long pos = meus_offsets[b]++;
            tear_output[pos] = v;
        }

        pthread_barrier_wait(&tear_barrier);

        if (tid == 0)
            return NULL;
    }

    return NULL;
}

// ---

static int tear_pool_init(int nthreads, int nbins)
{
    tear_nthreads = nthreads;
    tear_nbins = nbins;

    tear_counts = calloc((size_t)nthreads * nbins, sizeof(long long));
    tear_offsets = calloc((size_t)nthreads * nbins, sizeof(long long));

    if (!tear_counts || !tear_offsets)
        return -1;

    if (pthread_barrier_init(&tear_barrier, NULL, nthreads) != 0)
        return -1;

    tear_ids[0] = 0;

    for (int i = 1; i < nthreads; i++)
    {
        tear_ids[i] = i;

        if (pthread_create(&tear_threads[i], NULL, tear_worker, &tear_ids[i]) != 0)
            return -1;
    }

    tear_ready = 1;

    return 0;
}

// ---

int parallel_multiPartition(const long long *Input, long long *Output, long long nElements,
                            const long long *Limits, int nbins, long long *Pos, int nthreads)
{
    // calcula o histograma e o posicionamento inicial de cada bin
    // depois usa o posicionamento para preencher o output

    if (nthreads == 1) {
        long long *hist = calloc(nbins, sizeof(long long));
        long long *cursor = malloc((size_t)nbins * sizeof(long long));

        if (!hist || !cursor) {
            free(hist);
            free(cursor);
            return -1;
        }

        for (long long i = 0; i < nElements; i++)
        {
            int b = find_bin(Input[i], Limits, nbins);
            hist[b]++;
        }

        long long acumulado = 0;

        for (int b = 0; b < nbins; b++)
        {
            cursor[b] = Pos[b] = acumulado;
            acumulado += hist[b];
        }

        for (long long i = 0; i < nElements; i++) 
        {
            long long v = Input[i];
            int b = find_bin(v, Limits, nbins);

            Output[cursor[b]++] = v;
        }

        free(hist);
        free(cursor);

        return 0;
    }

    if (!tear_ready) {
        if (tear_pool_init(nthreads, nbins) != 0)
            return -1;
    }

    if (nthreads != tear_nthreads || nbins != tear_nbins)
        return -1;

    tear_input = Input;
    tear_output = Output;
    tear_limits = Limits;
    tear_pos = Pos;
    tear_nelements = nElements;

    tear_worker(&tear_ids[0]);

    return 0;
}

// ----------------- Redistribuicao MPI das faixas ----------------

static long long tamanho_faixa_local(int bin, const long long *pos,
                                     long long nelements_local, int nbins)
{
    long long ini = pos[bin];
    long long fim = (bin == nbins - 1) ? nelements_local : pos[bin + 1];

    return fim - ini;
}

// ---

static int redistribui_faixas(const long long *saida_local, const long long *pos_local,
                                       long long nelements_local, int nbins, int rank, int nprocs,
                                       long long **saida_recebida, long long **pos_recebida,
                                       long long *nelements_recebidos)
{
    int bins_por_rank = nbins / nprocs;

    int *send_counts = calloc(nprocs, sizeof(int));
    int *send_displs = calloc(nprocs, sizeof(int));
    int *recv_counts = calloc(nprocs, sizeof(int));
    int *recv_displs = calloc(nprocs, sizeof(int));

    long long *send_bin_counts = calloc((size_t)nprocs * bins_por_rank, sizeof(long long));

    long long *recv_bin_counts = calloc((size_t)nprocs * bins_por_rank, sizeof(long long));

    if (!send_counts || !send_displs || !recv_counts || !recv_displs ||
        !send_bin_counts || !recv_bin_counts) {
        free(send_counts);
        free(send_displs);
        free(recv_counts);
        free(recv_displs);
        free(send_bin_counts);
        free(recv_bin_counts);
        return -1;
    }

    // para cada destino, junta as faixas adjacentes que pertencem a ele

    for (int destino = 0; destino < nprocs; destino++)
    {
        int primeira_faixa = destino * bins_por_rank;
        int depois_da_ultima = primeira_faixa + bins_por_rank;

        long long ini = pos_local[primeira_faixa];
        long long fim = (depois_da_ultima == nbins) ? nelements_local : pos_local[depois_da_ultima];

        send_displs[destino] = (int)ini;
        send_counts[destino] = (int)(fim - ini);

        for (int j = 0; j < bins_por_rank; j++)
        {
            int bin_global = primeira_faixa + j;

            send_bin_counts[destino * bins_por_rank + j] =
                tamanho_faixa_local(bin_global, pos_local, nelements_local, nbins);
        }
    }

    // cada rank avisa quanto vai enviar para cada outro rank

    MPI_Alltoall(send_counts, 1, MPI_INT, recv_counts, 1, MPI_INT, MPI_COMM_WORLD);

    // tambem enviamos as contagens internas de cada faixa do bloco agregado
    // isso sera usado para reorganizar localmente depois

    MPI_Alltoall(send_bin_counts, bins_por_rank, MPI_LONG_LONG, recv_bin_counts,
                 bins_por_rank, MPI_LONG_LONG, MPI_COMM_WORLD);

    long long total_recebido = 0;

    for (int origem = 0; origem < nprocs; origem++)
    {
        recv_displs[origem] = (int)total_recebido;
        total_recebido += recv_counts[origem];
    }

    long long tamanho_alloc = total_recebido > 0 ? total_recebido : 1;

    long long *buffer_recebido = malloc((size_t)tamanho_alloc * sizeof(long long));

    long long *saida_final = malloc((size_t)tamanho_alloc * sizeof(long long));

    long long *pos_final = malloc((size_t)bins_por_rank * sizeof(long long));

    if (!buffer_recebido || !saida_final || !pos_final) {
        free(send_counts);
        free(send_displs);
        free(recv_counts);
        free(recv_displs);
        free(send_bin_counts);
        free(recv_bin_counts);
        free(buffer_recebido);
        free(saida_final);
        free(pos_final);
        return -1;
    }

    // cada rank envia blocos agregados de faixas adjacentes

    MPI_Alltoallv(saida_local, send_counts, send_displs, MPI_LONG_LONG, buffer_recebido,
                  recv_counts, recv_displs, MPI_LONG_LONG, MPI_COMM_WORLD);

    // reorganizamos localmente

    long long acumulado = 0;

    for (int j = 0; j < bins_por_rank; j++)
    {
        pos_final[j] = acumulado;

        long long total_bin = 0;

        for (int origem = 0; origem < nprocs; origem++)
            total_bin += recv_bin_counts[origem * bins_por_rank + j];

        acumulado += total_bin;
    }

    long long *cursor_bin = malloc((size_t)bins_por_rank * sizeof(long long));

    if (!cursor_bin) {
        free(send_counts);
        free(send_displs);
        free(recv_counts);
        free(recv_displs);
        free(send_bin_counts);
        free(recv_bin_counts);
        free(buffer_recebido);
        free(saida_final);
        free(pos_final);
        return -1;
    }

    for (int j = 0; j < bins_por_rank; j++)
        cursor_bin[j] = pos_final[j];

    for (int origem = 0; origem < nprocs; origem++)
    {
        long long cursor_origem = recv_displs[origem];

        for (int j = 0; j < bins_por_rank; j++)
        {
            long long qtd = recv_bin_counts[origem * bins_por_rank + j];

            if (qtd > 0) {
                memcpy(saida_final + cursor_bin[j],
                       buffer_recebido + cursor_origem,
                       (size_t)qtd * sizeof(long long));
            }

            cursor_bin[j] += qtd;
            cursor_origem += qtd;
        }
    }

    *saida_recebida = saida_final;
    *pos_recebida = pos_final;
    *nelements_recebidos = total_recebido;

    free(send_counts);
    free(send_displs);
    free(recv_counts);
    free(recv_displs);
    free(send_bin_counts);
    free(recv_bin_counts);
    free(buffer_recebido);
    free(cursor_bin);

    (void)rank;

    return 0;
}

// ------------------- Verificacao de corretude -------------------

void verifica_particoesLocais(const long long *Input, long long *Output, long long nElements,
                              const long long *Limits, int nbins, long long *Pos, int nthreads)
{
    (void)nthreads;

    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    int ok = 1;

    long long *reconta_input = calloc(nbins, sizeof(long long));
    long long *reconta_output = calloc(nbins, sizeof(long long));

    if (!reconta_input || !reconta_output) {
        ultima_verificacao_local_ok = 0;
        fprintf(stderr, "Rank %d: erro de alocacao na verificacao.\n", rank);
        free(reconta_input);
        free(reconta_output);
        printf("===> particionamento local COM ERROS no rank %d\n", rank);
        return;
    }

    for (long long i = 0; i < nElements; i++)
    {
        int b = find_bin(Input[i], Limits, nbins);
        reconta_input[b]++;
    }

    for (int b = 0; b < nbins; b++)
    {
        if (Pos[b] < 0 || Pos[b] > nElements)
            ok = 0;

        if (b > 0 && Pos[b] < Pos[b - 1])
            ok = 0;
    }

    for (int b = 0; b < nbins; b++)
    {
        long long ini = Pos[b];
        long long fim = (b == nbins - 1) ? nElements : Pos[b + 1];

        if (ini < 0 || fim < ini || fim > nElements) {
            ok = 0;
            continue;
        }

        reconta_output[b] = fim - ini;

        for (long long i = ini; i < fim; i++)
        {
            long long v = Output[i];

            int pertence = (v >= Limits[b]) && ((b == nbins - 1) || (v < Limits[b + 1]));

            if (!pertence) {
                ok = 0;
                fprintf(stderr, "Rank %d: valor %lld fora da faixa %d [%lld, %lld)\n",
                        rank, v, b, Limits[b], Limits[b + 1]);
                break;
            }
        }
    }

    for (int b = 0; b < nbins; b++) 
    {
        if (reconta_input[b] != reconta_output[b]) {
            ok = 0;
            fprintf(stderr, "Rank %d: faixa %d tem contagem diferente: input=%lld output=%lld\n",
                    rank, b, reconta_input[b], reconta_output[b]);
        }
    }

    free(reconta_input);
    free(reconta_output);

    ultima_verificacao_local_ok = ok;

    if (ok)
        printf("===> particionamento local CORRETO no rank %d\n", rank);
    else
        printf("===> particionamento local COM ERROS no rank %d\n", rank);
}

// ---

static int checa_particoesGlobais(const long long *Output, long long nElements,
                                  const long long *Limits, int nbins, long long *Pos)
{
    int rank, nprocs;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    int bins_por_rank = nbins / nprocs;
    int primeira_faixa = rank * bins_por_rank;

    int ok_local = 1;

    for (int j = 0; j < bins_por_rank; j++)
    {
        int bin_global = primeira_faixa + j;

        long long ini = Pos[j];
        long long fim = (j == bins_por_rank - 1) ? nElements : Pos[j + 1];

        if (ini < 0 || fim < ini || fim > nElements) {
            ok_local = 0;
            continue;
        }

        for (long long i = ini; i < fim; i++)
        {
            long long v = Output[i];

            int pertence = (v >= Limits[bin_global]) &&
                           ((bin_global == nbins - 1) || (v < Limits[bin_global + 1]));

            if (!pertence) {
                ok_local = 0;

                fprintf(stderr, "Rank %d: valor %lld fora da faixa global %d [%lld, %lld)\n",
                        rank, v, bin_global, Limits[bin_global], Limits[bin_global + 1]);

                break;
            }
        }
    }

    int ok_global = 0;

    MPI_Allreduce(&ok_local, &ok_global, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);

    return ok_global;
}

// ---

void verifica_particoesGlobais(const long long *Input, long long *Output, long long nElements,
                               const long long *Limits, int nbins, long long *Pos, int nthreads)
{
    (void)Input;
    (void)Output;
    (void)nElements;
    (void)Limits;
    (void)nbins;
    (void)Pos;
    (void)nthreads;

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (rank == 0) {
        if (corretude_global_acumulada)
            printf("\nparticionamento global CORRETO\n");
        else
            printf("\nparticionamento global COM ERROS\n");
    }
}

// ----------------------------- MAIN -----------------------------

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);

    int rank, nprocs;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    long long nelements_total;
    int npivots, nbins, nthreads, nr;
    int flag_verify = 0;

    if (argc == 7) {
        if (strcmp(argv[6], "-Verify") == 0)
            flag_verify = 1;
        else {
            if (rank == 0)
                fprintf(stderr, "Opcao desconhecida: %s\n", argv[6]);

            MPI_Finalize();
            return 1;
        }
    } else if (argc != 6) {
        if (rank == 0)
            fprintf(stderr, "Uso: %s <nelements> <npivots> <nbins> <nthreads> <nr> [-Verify]\n", argv[0]);

        MPI_Finalize();
        return 1;
    }

    nelements_total = strtoll(argv[1], NULL, 10);
    npivots = atoi(argv[2]);
    nbins = atoi(argv[3]);
    nthreads = atoi(argv[4]);
    nr = atoi(argv[5]);

    if (nelements_total <= 0 || npivots < 2 || nbins < 1 ||
        nthreads < 1 || nthreads > MAX_THREADS || nr < 1) {
        if (rank == 0)
            fprintf(stderr, "Erro: parametros invalidos.\n");

        MPI_Finalize();
        return 1;
    }

    if (npivots < nbins || npivots > nelements_total) {
        if (rank == 0)
            fprintf(stderr, "Erro: npivots deve ser >= nbins e <= nelements.\n");

        MPI_Finalize();
        return 1;
    }

    if (nelements_total % nprocs != 0) {
        if (rank == 0)
            fprintf(stderr, "Erro: nelements precisa ser divisivel pelo numero de processos MPI.\n");

        MPI_Finalize();
        return 1;
    }

    if (npivots % nprocs != 0) {
        if (rank == 0)
            fprintf(stderr, "Erro: npivots precisa ser divisivel pelo numero de processos MPI.\n");

        MPI_Finalize();
        return 1;
    }

    if (nbins % nprocs != 0) {
        if (rank == 0)
            fprintf(stderr, "Erro: nbins precisa ser multiplo do numero de processos MPI.\n");

        MPI_Finalize();
        return 1;
    }

    nTotalElements = nelements_total; 
    long long nelements_local = nTotalElements / nprocs;
    int npivots_local = npivots / nprocs;

    long long *entrada_local = malloc((size_t)nelements_local * sizeof(long long));
    long long *saida_local = malloc((size_t)nelements_local * sizeof(long long));
    long long *pos_local = malloc((size_t)nbins * sizeof(long long));
    long long *limits = malloc((size_t)(nbins + 1) * sizeof(long long));
    long long *pivos_local = malloc((size_t)npivots_local * sizeof(long long));

    long long *pivos_globais = NULL;
    long long *entrada_serial = NULL;
    long long *saida_serial = NULL;
    long long *pos_serial = NULL;

    if (rank == 0) {
        pivos_globais = malloc((size_t)npivots * sizeof(long long));
        entrada_serial = malloc((size_t)nTotalElements * sizeof(long long));
        saida_serial = malloc((size_t)nTotalElements * sizeof(long long));
        pos_serial = malloc((size_t)nbins * sizeof(long long));
    }

    if (!entrada_local || !saida_local || !pos_local || !limits || !pivos_local || 
        (rank == 0 && (!pivos_globais || !entrada_serial || !saida_serial || !pos_serial))) {
        fprintf(stderr, "Rank %d: erro de alocacao.\n", rank);

        free(entrada_local);
        free(saida_local);
        free(pos_local);
        free(limits);
        free(pivos_local);
        free(pivos_globais);
        free(entrada_serial);
        free(saida_serial);
        free(pos_serial);

        MPI_Finalize();
        return 1;
    }

    size_t LLC = 6 * 1024 * 1024;
    size_t buf_size = 3 * LLC;

    char *evict_buf = malloc(buf_size);

    if (!evict_buf) {
        fprintf(stderr, "Rank %d: erro ao alocar evict_buf.\n", rank);

        free(entrada_local);
        free(saida_local);
        free(pos_local);
        free(limits);
        free(pivos_local);
        free(pivos_globais);
        free(entrada_serial);
        free(saida_serial);
        free(pos_serial);

        MPI_Finalize();
        return 1;
    }

    memset(evict_buf, 0, buf_size);

    if (rank == 0) {
        printf("=== MPI + Pthreads Multipartition - Metodo B ===\n");
        printf("Total elements : %lld\n", nTotalElements);
        printf("MPI processes  : %d\n", nprocs);
        printf("Local elements : %lld\n", nelements_local);
        printf("Pivots         : %d\n", npivots);
        printf("Bins           : %d\n", nbins);
        printf("Bins/rank      : %d\n", nbins / nprocs);
        printf("Threads/rank   : %d\n", nthreads);
        printf("Rounds         : %d\n", nr);
        printf("Verify         : %s\n\n", flag_verify ? "ON" : "OFF");

        char label_par[64];
        snprintf(label_par, sizeof(label_par), "T(np:%d x nth:%d)", nprocs, nthreads);

        if (flag_verify) {
            printf("%-5s ; %12s ; %18s ; %10s ; %-9s\n",
                "Round", "T(part-ser)", label_par, "Speedup", "OK?");
            printf("%-5s ; %12s ; %18s ; %10s ; %-9s\n",
                "-----", "------------", "------------------", "----------", "---------");
        } else {
            printf("%-5s ; %12s ; %18s ; %10s\n",
                "Round", "T(part-ser)", label_par, "Speedup");
            printf("%-5s ; %12s ; %18s ; %10s\n",
                "-----", "------------", "------------------", "----------");
        }
    }

    long long *ultima_saida_mpi = NULL;
    long long *ultima_pos_mpi = NULL;
    long long ultimo_nelements_mpi = 0;

    double soma_t_part_ser = 0.0;
    double soma_t_part_par = 0.0;
    double soma_speedup = 0.0;
    int ok_global = 1;

    srand(2025 * 100 + rank);
    for (int rodada = 1; rodada <= nr; rodada++) 
    {
        for (long long i = 0; i < nelements_local; i++)
            entrada_local[i] = rand64();

        escolhe_pivos_locais(entrada_local, nelements_local,
                             pivos_local, npivots_local);

        // cada rank envia seus pivos_local e o rank 0 recebe tudo em pivos_globais

        MPI_Gather(pivos_local, npivots_local, MPI_LONG_LONG, pivos_globais, 
                   npivots_local, MPI_LONG_LONG, 0, MPI_COMM_WORLD);

        if (rank == 0)
            monta_limites_por_pivos(pivos_globais, npivots, nbins, limits);

        // rank 0 envia o vetor limits para todos os ranks

        MPI_Bcast(limits, nbins + 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);

        // junta no rank 0 todos os pedacos gerados localmente
        // para medir o particionamento serial com o vetor completo

        MPI_Gather(entrada_local, (int)nelements_local, MPI_LONG_LONG, entrada_serial, 
                   (int)nelements_local, MPI_LONG_LONG, 0, MPI_COMM_WORLD);

        double t_part_ser = 0.0;
        int ok_serial = 1;

        if (rank == 0) {
            evict_cache(evict_buf, buf_size);

            chronometer_t chrono_serial;
            chrono_reset(&chrono_serial);
            chrono_start(&chrono_serial);

            int ret_serial = parallel_multiPartition(entrada_serial, saida_serial, nTotalElements,
                                                     limits, nbins, pos_serial, 1);

            chrono_stop(&chrono_serial);

            t_part_ser = chrono_gettotal(&chrono_serial) / 1000000000.0;
            ok_serial = (ret_serial == 0);
        }

        MPI_Bcast(&ok_serial, 1, MPI_INT, 0, MPI_COMM_WORLD);

        // antes de medir o tempo do particionamento, garantir que todos os ranks chegaram

        MPI_Barrier(MPI_COMM_WORLD);

        evict_cache(evict_buf, buf_size);

        chronometer_t chrono;
        chrono_reset(&chrono);
        chrono_start(&chrono);

        int ret = parallel_multiPartition(entrada_local, saida_local, nelements_local,
                                          limits, nbins, pos_local, nthreads);

        long long *saida_mpi = NULL;
        long long *pos_mpi = NULL;
        long long nelements_mpi = 0;

        if (ret == 0)
            ret = redistribui_faixas(saida_local, pos_local, nelements_local, nbins,
                                     rank, nprocs, &saida_mpi, &pos_mpi, &nelements_mpi);

        chrono_stop(&chrono);

        double t_local = chrono_gettotal(&chrono) / 1000000000.0;

        int erro_exec_local = (ret != 0 || !ok_serial);
        int erro_exec_global = 0;

        MPI_Allreduce(&erro_exec_local, &erro_exec_global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);

        if (erro_exec_global) {
            if (rank == 0)
                fprintf(stderr, "Erro: falha durante o particionamento ou redistribuicao MPI.\n");

            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        int todos_ok = 1;

        if (flag_verify) {
            verifica_particoesLocais(entrada_local, saida_local, nelements_local, 
                                    limits, nbins, pos_local, nthreads);

            int todos_locais_ok = 0;

            MPI_Allreduce(&ultima_verificacao_local_ok, &todos_locais_ok,
                        1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);

            int global_round_ok = checa_particoesGlobais(saida_mpi, nelements_mpi,
                                                        limits, nbins, pos_mpi);

            if (!global_round_ok)
                corretude_global_acumulada = 0;

            todos_ok = todos_locais_ok && global_round_ok;

            if (!todos_ok)
                ok_global = 0;
        }

        double t_maior_rank = 0.0;

        // obtem o tempo do rank mais lento, que e tambem o tempo de conclusao final

        MPI_Reduce(&t_local, &t_maior_rank, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

        if (rank == 0) {
            double speedup = t_part_ser / t_maior_rank;

            soma_t_part_ser += t_part_ser;
            soma_t_part_par += t_maior_rank;
            soma_speedup += speedup;

            if (flag_verify) {
                printf("%-5d ; %12.6f ; %18.6f ; %10.3f ; %-9s\n",
                    rodada, t_part_ser, t_maior_rank, speedup, todos_ok ? "OK" : "FAIL");
            } else {
                printf("%-5d ; %12.6f ; %18.6f ; %10.3f\n",
                    rodada, t_part_ser, t_maior_rank, speedup);
            }
        }

        if (rodada == nr) {
            ultima_saida_mpi = saida_mpi;
            ultima_pos_mpi = pos_mpi;
            ultimo_nelements_mpi = nelements_mpi;
        } else {
            free(saida_mpi);
            free(pos_mpi);
        }
    }

    if (rank == 0) {
        double media_ser = soma_t_part_ser / nr;
        double media_par = soma_t_part_par / nr;
        double media_speedup = soma_speedup / nr;

        double meps_ser = nTotalElements / (media_ser * 1000000.0);
        double meps_par = nTotalElements / (media_par * 1000000.0);

        double eficiencia = (media_speedup / nthreads) * 100.0;

        char label_part_par[64];
        snprintf(label_part_par, sizeof(label_part_par),
                 "Avg T(np:%d x nth:%d)", nprocs, nthreads);

        if (flag_verify)
            printf("----- ; ------------ ; ------------------ ; ---------- ; ---------\n");
        else
            printf("----- ; ------------ ; ------------------ ; ----------\n");

        printf("\n=== Summary ===\n");
        printf("%-30s : %.6f s\n", "Avg T(part-ser)", media_ser);
        printf("%-30s : %.6f s\n", label_part_par, media_par);
        printf("%-30s : %.2f MEPS\n", "Avg throughput part-ser", meps_ser);
        printf("%-30s : %.2f MEPS\n", "Avg throughput part-par", meps_par);
        printf("%-30s : %.3fx\n", "Avg speedup", media_speedup);
        printf("%-30s : %.2f%%\n", "Parallel efficiency", eficiencia);

        if (flag_verify)
            printf("%-30s : %s\n", "Correctness", ok_global ? "PASS" : "FAIL");
    }

    if (flag_verify)
        verifica_particoesGlobais(entrada_local, ultima_saida_mpi, ultimo_nelements_mpi,
                                  limits, nbins, ultima_pos_mpi, nthreads);

    free(entrada_local);
    free(saida_local);
    free(pos_local);
    free(limits);
    free(pivos_local);
    free(pivos_globais);
    free(entrada_serial);
    free(saida_serial);
    free(pos_serial);
    free(evict_buf);
    free(ultima_saida_mpi);
    free(ultima_pos_mpi);

    MPI_Finalize();

    return ok_global ? 0 : 1;
}