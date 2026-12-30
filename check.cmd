@echo off
setlocal
cd /d "%~dp0"
call C:\FHYBuildTools\VC\Auxiliary\Build\vcvars64.bat -vcvars_ver=14.38 || exit /b 1
set "PATH=%CUDA_PATH_V12_1%\bin;C:\FHYBuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin;C:\FHYBuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja;%PATH%"
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=89 || exit /b 1
cmake --build build --parallel 2 || exit /b 1
ctest --test-dir build --output-on-failure -V
exit /b %errorlevel%
