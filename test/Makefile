# makefile only for test case of serial GMRES NFW sim for now

# C++ compiler
CC = g++
# test flags
testflags = -Wall -g
# optimization flags
optflags = -O3
optflags2 = -Ofast
# include path
#incl = /home/hangaa/NERS570/F26/final_project/NERS570_NFW_Final_Project/NFW/include
incl = /home/stumbarg/NERS570/F26/NERS570_NFW_Final_Project/NFW/include
# path to cpp files
#cpath = /home/hangaa/NERS570/F26/final_project/NERS570_NFW_Final_Project/NFW/src/
cpath = /home/stumbarg/NERS570/F26/NERS570_NFW_Final_Project/NFW/src/

test1.exe : run_sim_test1.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -I$(incl) -std=c++2a -o test1.exe run_sim_test1.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

test2.exe : run_sim_test2.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -I$(incl) -std=c++2a -o test2.exe run_sim_test2.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

test3.exe : run_sim_test3.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -I$(incl) -std=c++2a -o test3.exe run_sim_test3.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

test4.exe : run_sim_test4.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -I$(incl) -std=c++2a -o test4.exe run_sim_test4.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

test5.exe : run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -I$(incl) -std=c++2a -o test5.exe run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

# Valgrind debugging build
test5_valgrind.exe : run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) -g -O1 -fno-omit-frame-pointer -I$(incl) -std=c++2a -o test5_valgrind.exe run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

test5_map.exe : run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) $(optflags) -g -I$(incl) -std=c++2a -o test5_map.exe run_sim_test5.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

# Valgrind debugging build
test1_valgrind.exe : run_sim_test1.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp
	$(CC) -g -O1 -fno-omit-frame-pointer -I$(incl) -std=c++2a -o test1_valgrind.exe run_sim_test1.cpp $(cpath)Mesh.cpp $(cpath)MeshSerial.cpp $(cpath)Matrix.cpp $(cpath)DMparticle.cpp $(cpath)ILU.cpp $(cpath)LeapfrogSerial.cpp

clean:
	rm *.exe