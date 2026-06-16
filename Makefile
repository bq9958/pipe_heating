# pipe_heating Makefile
#   make <stem>         compile <stem>.c → binary <stem>
#   make pipe822_solid solid=1 mpi=1
#   make pipe822
#
# Frameworks:
#   *_solid          → src_pc_tube (qcc)
#   pipe822, pipe82  → ecipriano (QCC_NEW)

MCC = ../src/qcc
FLAGS = -O2 -lm -autolink
MACRO =

ifeq ($(dbg), 1)
	FLAGS = -g -lm -autolink
endif

ifeq ($(mpi), 1)
	MCC = CC99='mpicc -std=c99' ../src/qcc
	MACRO += -D_MPI=1
endif

ifeq ($(solid), 1)
	MACRO += -DUSE_MY_SOLID=1
endif

ifeq ($(source), 1)
	MACRO += -D_MPI=1
	SOURCE_FLAG = -source
else
	SOURCE_FLAG =
endif

INCLUDES_PC = -I../sandbox/tianlong/microlayer/src_pc_tube -I../vtu
INCLUDES_ECI = -I../sandbox/ecipriano/src -I../vtu

QCC_NEW = CC99='mpicc -std=c99 -D_GNU_SOURCE' ../src/qcc

# === src_pc_tube cases (*_solid) ===
%_solid: %_solid.c
	$(MCC) $(SOURCE_FLAG) $(MACRO) $< -o $@ $(FLAGS) $(INCLUDES_PC)

# === ecipriano cases (pipe822, pipe82) ===
pipe822: pipe822.c
	$(QCC_NEW) $(SOURCE_FLAG) $(MACRO) $< -o $@ $(FLAGS) $(INCLUDES_ECI)

pipe82: pipe82.c
	$(QCC_NEW) $(SOURCE_FLAG) $(MACRO) $< -o $@ $(FLAGS) $(INCLUDES_ECI)

# === generic catch-all (assume src_pc_tube) ===
%: %.c
	$(MCC) $(SOURCE_FLAG) $(MACRO) $< -o $@ $(FLAGS) $(INCLUDES_PC)

clean:
	rm -f pipe822 pipe82 pipe822_solid *.o _*.c
	rm -rf data

.PHONY: clean
