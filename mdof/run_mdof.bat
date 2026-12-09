@echo off
cd /d "%~dp0"
if not exist venv\Scripts\python.exe (
  python -m venv venv
)
venv\Scripts\python.exe -m pip install -q openseespy matplotlib streamlit pandas
venv\Scripts\python.exe -m streamlit run mdof_app.py
pause
