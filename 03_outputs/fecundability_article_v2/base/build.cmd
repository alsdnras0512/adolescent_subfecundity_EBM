@echo off
setlocal
where cl >nul 2>nul
if errorlevel 1 (
    echo Open an x64 Visual Studio Developer Command Prompt and run this script.
    exit /b 1
)
pushd "%~dp0"
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /O2 /LD cooperative.cpp /link /OUT:cooperative.dll
if errorlevel 1 (
    popd
    exit /b 1
)
cl /nologo /std:c++17 /O2 /LD shuffle.cpp /link /OUT:shuffle.dll
set "result=%ERRORLEVEL%"
popd
exit /b %result%
