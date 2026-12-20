@echo off
rem Runs every *.gjf in the numbered material folders with g16 (original\ copies are not run).
rem A job whose .out already ends in Normal termination is skipped, so it can be restarted.
setlocal enabledelayedexpansion
for /d %%d in (0*) do (
  for %%f in ("%%d\*.gjf") do (
    set done=0
    if exist "%%~dpnf.out" findstr /c:"Normal termination" "%%~dpnf.out" >nul && set done=1
    if !done!==0 (
      pushd "%%~dpf"
      echo running %%~nxf
      g16 "%%~nxf" "%%~nf.out"
      popd
    )
  )
)
