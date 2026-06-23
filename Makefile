CC = mpicc
CFLAGS = -Wall -Wextra -O3 -std=gnu11 -fgnu89-inline -D_GNU_SOURCE
LDFLAGS = -pthread -lm

TARGET = MPI+Pthreads-Multipartition
SRC = faixas_mpi.c

all: $(TARGET)

$(TARGET): $(SRC) chrono.c
	$(CC) $(CFLAGS) -o $(TARGET) $(SRC) $(LDFLAGS)

clean:
	rm -f $(TARGET)