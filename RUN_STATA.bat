@echo off
rem Double-click this file to run the model in Stata from the prepared data (stages 2-6).
rem It needs Stata 16 or newer; Python is not needed. It takes about 2 hours.
rem The results are written to the outputs folder; the window says when it is finished.
cd /d "%~dp0"
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_all.ps1" -Engine stata -From regressions %*
echo.
if errorlevel 1 (
  echo The run stopped with an error. The message above names the log file in logs\stata to look at.
) else (
  echo Finished. The tables are in outputs\tables_v2.
)
pause
