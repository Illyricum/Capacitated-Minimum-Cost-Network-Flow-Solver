cmake_minimum_required(VERSION 4.0)
project(Capacitated_Network_Linear_Problem_Solver)

set(CMAKE_CXX_STANDARD 20)

add_executable(Capacitated_Network_Linear_Problem_Solver main.cpp)
target_link_options(Capacitated_Network_Linear_Problem_Solver PRIVATE -static -static-libgcc -static-libstdc++)
