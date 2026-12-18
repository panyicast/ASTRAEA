@echo off
setlocal
chcp 65001 >nul

set "ROOT_DIR=%~dp0"
set "SERVE_SCRIPT=%ROOT_DIR%webui\serve.py"
set "VENV_PYTHON=%ROOT_DIR%hpop\.venv\Scripts\python.exe"

if not exist "%SERVE_SCRIPT%" (
    echo [ERROR] Could not find "%SERVE_SCRIPT%".
    pause
    exit /b 1
)

if exist "%VENV_PYTHON%" (
    "%VENV_PYTHON%" "%SERVE_SCRIPT%" %*
    goto :done
)

where uv >nul 2>&1
if %errorlevel%==0 (
    uv run --directory "%ROOT_DIR%hpop" python "%SERVE_SCRIPT%" %*
    goto :done
)

where python >nul 2>&1
if %errorlevel%==0 (
    python "%SERVE_SCRIPT%" %*
    goto :done
)

where py >nul 2>&1
if %errorlevel%==0 (
    py -3 "%SERVE_SCRIPT%" %*
    goto :done
)

echo [ERROR] No Python interpreter or uv found.
echo Please install uv or Python 3.12+, or run "uv sync" inside hpop\.
pause
exit /b 1

:done
set "EXIT_CODE=%errorlevel%"
if not "%EXIT_CODE%"=="0" (
    echo.
    echo [ERROR] WebUI server exited with code %EXIT_CODE%.
    pause
)
exit /b %EXIT_CODE%
