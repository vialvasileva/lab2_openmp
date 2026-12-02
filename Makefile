CXX = /usr/bin/clang++
OMP = /opt/homebrew/opt/libomp
CXXFLAGS = -std=c++17 -O3 -Xpreprocessor -fopenmp -I$(OMP)/include
LDFLAGS = -L$(OMP)/lib -Wl,-rpath,$(OMP)/lib -lomp

all: task_1_pi/pi task_2_hull/hull task_3_dirichlet/dirichlet task_4_option/option

task_1_pi/pi: task_1_pi/pi.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

task_2_hull/hull: task_2_hull/hull.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

task_3_dirichlet/dirichlet: task_3_dirichlet/dirichlet.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

task_4_option/option: task_4_option/option.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

clean:
	rm -f task_1_pi/pi task_2_hull/hull task_3_dirichlet/dirichlet task_4_option/option
