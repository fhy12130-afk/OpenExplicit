@echo off
setlocal
cd /d "%~dp0"

if not defined OPENEXPLICIT_JOBS set "OPENEXPLICIT_JOBS=2"

where cl.exe >nul 2>nul
if not errorlevel 1 goto :have_msvc

if not exist "C:\FHYBuildTools\VC\Auxiliary\Build\vcvars64.bat" goto :find_vswhere
call "C:\FHYBuildTools\VC\Auxiliary\Build\vcvars64.bat" -vcvars_ver=14.38 || exit /b 1
set "PATH=C:\FHYBuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin;C:\FHYBuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja;%PATH%"
goto :have_msvc

:find_vswhere
if not exist "%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" (
    echo MSVC cl.exe not in PATH and vswhere.exe not found.>&2
    exit /b 1
)
set "VS_DIR="
for /f "usebackq tokens=*" %%i in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VS_DIR=%%i"
if not defined VS_DIR (
    echo Visual Studio C++ Build Tools not found.>&2
    exit /b 1
)
call "%VS_DIR%\VC\Auxiliary\Build\vcvars64.bat" || exit /b 1

:have_msvc
if defined CUDA_PATH if exist "%CUDA_PATH%\bin\nvcc.exe" set "PATH=%CUDA_PATH%\bin;%PATH%"
if defined CUDA_PATH_V12_1 if exist "%CUDA_PATH_V12_1%\bin\nvcc.exe" set "PATH=%CUDA_PATH_V12_1%\bin;%PATH%"

set "CMAKE_EXTRA="
where ninja.exe >nul 2>nul && set "CMAKE_EXTRA=-G Ninja"

where nvcc.exe >nul 2>nul
if errorlevel 1 goto :cpu_only

if defined OPENEXPLICIT_CUDA_ARCH (
    set "CMAKE_CUDA_ARGS=-DCMAKE_CUDA_ARCHITECTURES=%OPENEXPLICIT_CUDA_ARCH%"
    goto :run_cmake
)
if exist "C:\FHYBuildTools\VC\Auxiliary\Build\vcvars64.bat" (
    set "CMAKE_CUDA_ARGS=-DCMAKE_CUDA_ARCHITECTURES=89"
) else (
    set "CMAKE_CUDA_ARGS=-DCMAKE_CUDA_ARCHITECTURES=native"
)
goto :run_cmake

:cpu_only
echo [OpenExplicit] NVCC not found; configuring CPU-only build...
set "CMAKE_CUDA_ARGS=-DOPENEXPLICIT_ENABLE_CUDA=OFF"

:run_cmake
cmake -S . -B build %CMAKE_EXTRA% -DCMAKE_BUILD_TYPE=Release %CMAKE_CUDA_ARGS% || exit /b 1
cmake --build build --config Release --parallel %OPENEXPLICIT_JOBS% || exit /b 1
ctest --test-dir build -C Release --output-on-failure -V %OPENEXPLICIT_CTEST_ARGS%
exit /b %errorlevel%
