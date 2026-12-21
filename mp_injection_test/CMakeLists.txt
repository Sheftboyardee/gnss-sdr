cmake_minimum_required(VERSION 3.16)
project(mp_injection_test LANGUAGES CXX)
enable_testing()
add_executable(test_mp_injection test_mp_injection.cc)
target_compile_features(test_mp_injection PRIVATE cxx_std_17)
target_include_directories(test_mp_injection PRIVATE
    ../src/algorithms/tracking/libs ../src/core/system_parameters)
add_test(NAME mp_injection COMMAND test_mp_injection)
add_executable(test_o20 test_o20.cc)
target_compile_features(test_o20 PRIVATE cxx_std_17)
target_include_directories(test_o20 PRIVATE
    ../src/algorithms/tracking/libs ../src/core/system_parameters)
add_test(NAME o20 COMMAND test_o20)
