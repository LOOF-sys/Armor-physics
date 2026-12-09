@echo off
rem Builds ArmorSim (Release) with the CMake that ships with Visual Studio 2022.
setlocal
set "CMAKE=cmake"
where cmake >nul 2>nul
if errorlevel 1 (
  for /f "usebackq tokens=*" %%i in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -property installationPath`) do set "VSDIR=%%i"
  set "CMAKE=%VSDIR%\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
)
if not exist external\imgui\imgui.cpp (
  echo Fetching Dear ImGui v1.91.5...
  git clone --depth 1 --branch v1.91.5 https://github.com/ocornut/imgui.git external\imgui || goto :fail
)
if not exist external\ImGuizmo\src\ImGuizmo.cpp (
  echo Fetching ImGuizmo...
  git clone --depth 1 https://github.com/CedricGuillemet/ImGuizmo.git external\ImGuizmo || goto :fail
)
"%CMAKE%" -S . -B build -G "Visual Studio 17 2022" -A x64 || goto :fail
"%CMAKE%" --build build --config Release -- /m || goto :fail
echo.
echo Built: build\Release\ArmorSim.exe   (run it from this folder so assets\ resolve)
echo        build\Release\ArmorBench.exe (headless physics runner, --list for presets)
exit /b 0
:fail
echo Build failed.
exit /b 1
