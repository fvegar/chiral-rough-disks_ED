CC      = gcc
CFLAGS  = -O2 -std=c11 -Wall -Wextra -Isrc
LDLIBS  = -lm

SRC_DIR  = src
TEST_DIR = tests

CORE_SRCS = $(SRC_DIR)/params.c $(SRC_DIR)/particles.c \
            $(SRC_DIR)/dynamics.c $(SRC_DIR)/pqueue_collisions.c
CORE_OBJS = $(CORE_SRCS:.c=.o)

.PHONY: all test clean

all: disksim

disksim: $(CORE_OBJS) $(SRC_DIR)/main.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

test: test_pqueue test_dynamics integration_smoke_drag test_haff
	@echo "--- ejecutando test_pqueue ---"
	./test_pqueue
	@echo "--- ejecutando test_dynamics ---"
	./test_dynamics
	@echo "--- ejecutando integration_smoke_drag ---"
	./integration_smoke_drag
	@echo "--- ejecutando test_haff ---"
	./test_haff

test_pqueue: $(SRC_DIR)/pqueue_collisions.o $(TEST_DIR)/test_pqueue.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_dynamics: $(CORE_OBJS) $(TEST_DIR)/test_dynamics.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

integration_smoke_drag: $(CORE_OBJS) $(TEST_DIR)/integration_smoke_drag.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test_haff: $(CORE_OBJS) $(TEST_DIR)/test_haff.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

clean:
	rm -f $(SRC_DIR)/*.o $(TEST_DIR)/*.o \
	      disksim test_pqueue test_dynamics \
	      integration_smoke_drag test_haff energy.dat
