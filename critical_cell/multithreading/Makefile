FC = gfortran
FFLAGS = -Wall -Wextra -O2 -pedantic -fopenmp
THREADS ?= 1

OBJECTS = grid_module.o main.o
EXECUTABLE = critical_cell

# Use /usr/bin/time for more detailed output, or just 'time' for the shell default
TIME = /usr/bin/time -p

# Visualization settings
VIS_SCRIPT = ../2d/visualise.py
VIS_OUTPUT = animation.mp4
VIS_FPS = 15
VIS_GRID_SIZE ?= 64 64

all: $(EXECUTABLE)

debug: FFLAGS += -g -fcheck=bounds
debug: $(EXECUTABLE)

$(EXECUTABLE): $(OBJECTS)
	@echo "Linking executable..."
	@$(TIME) $(FC) $(FFLAGS) -o $@ $^

grid_module.o: grid_module.f90
	@echo "Compiling grid_module..."
	@$(TIME) $(FC) $(FFLAGS) -c grid_module.f90

main.o: main.f90 grid_module.o
	@echo "Compiling main..."
	@$(TIME) $(FC) $(FFLAGS) -c main.f90

clean:
	rm -f *.o *.mod $(EXECUTABLE)

# ARGS: grid size, number of grains, random seed
run: $(EXECUTABLE)
	@echo "Running execution timer with $(THREADS) threads..."
	@OMP_NUM_THREADS=$(THREADS) time ./$(EXECUTABLE) $(ARGS)

visualise:
	@echo "Generating visualization..."
	@$(TIME) uv run $(VIS_SCRIPT) --output $(VIS_OUTPUT) --fps $(VIS_FPS) --grid-size $(VIS_GRID_SIZE)

rebuild: clean all

pipeline: clean run visualise

.PHONY: all debug clean run rebuild visualise pipeline
