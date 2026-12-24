# make        compile tous les .cpp de src/ en un exécutable : ./run
# make test   compile tests.cpp (à la racine) et lance les tests : ./tests
# make clean  supprime les fichiers compilés
# make -j8 compile plusieurs fichiers en parallèle

CXX      = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -Isrc -MMD -MP

SRC = $(wildcard src/*.cpp)
OBJ = $(SRC:.cpp=.o)
EXE = run


CODE_OBJ = $(filter-out src/main.o, $(OBJ))

$(EXE): $(OBJ)
	$(CXX) $(OBJ) -o $(EXE)

src/%.o: src/%.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Tests
tests.o: tests.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

tests: tests.o $(CODE_OBJ)
	$(CXX) tests.o $(CODE_OBJ) -o tests

test: tests
	./tests

clean:
	rm -f src/*.o src/*.d tests.o tests.d $(EXE) tests *.csv

.PHONY: test clean

-include $(OBJ:.o=.d) tests.d