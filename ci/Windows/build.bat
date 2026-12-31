call "%ONEAPI_ROOT%\setvars.bat"

set CONFIG_TYPE="Release"

IF "%~1"=="-d" set CONFIG_TYPE="Debug"

cmake . -LA -B cmbuild ^
  -DSET_DEVCOMMIT=ON ^
  -DUSE_FFTW=ON ^
  -DUSE_HYPRE=ON ^
  -DUSE_LEVMAR=ON ^
  -DUSE_MKL=ON ^
  -DUSE_MMG=ON ^
  -DUSE_ZLIB=ON ^
  -DUSE_NLOPT=ON ^
  -DFFTW_LIB="C:\usr\local\febio\vcpkg_installed\x64-windows\lib\fftw3.lib" ^
  -DHYPRE_LIB="C:\usr\local\lib\HYPRE.lib" ^
  -DMMG_LIB="C:\usr\local\lib\mmg3d.lib" ^
  -DMMGS_LIB="C:\usr\local\lib\mmgs.lib" ^
  -DLEVMAR_INC="C:\usr\local\include\levmar" ^
  -DLEVMAR_LIB="C:\usr\local\lib\levmar.lib" ^
  -DNLOPT_INC="C:\usr\local\include" ^
  -DNLOPT_LIB="C:\usr\local\lib\nlopt.lib"
if errorlevel 1 exit /b 1

cd "cmbuild"
if errorlevel 1 exit /b 1

msbuild /p:configuration=Release /maxCpuCount:%NUMBER_OF_PROCESSORS% ALL_BUILD.vcxproj
if errorlevel 1 exit /b 1

copy /Y "%ONEAPI_ROOT%\compiler\latest\windows\redist\intel64_win\compiler\libiomp5md.dll" "bin\Release\" >nul
if errorlevel 1 exit /b 1

copy /Y "C:\usr\local\febio\vcpkg_installed\x64-windows\bin\fftw3.dll" "bin\Release\" >nul
if errorlevel 1 exit /b 1

copy /Y "C:\usr\local\febio\vcpkg_installed\x64-windows\bin\zlib1.dll" "bin\Release\" >nul
if errorlevel 1 exit /b 1

cd ..
exit /b 0
