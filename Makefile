sim: sim.cpp
	g++ -O3 -std=c++17 -ffast-math -march=native -fopenmp $< -o $@

run: sim design.txt
	./sim 200 0 19 > main.txt
	./sim 40 19 30 > stress.txt
	./sim 100 30 46 > hyper.txt
	./sim 200 46 62 > physical.txt
