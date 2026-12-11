@echo off
cd /d "%~dp0"
echo === Etapa 3: otimizacao (Abaqus) ===
call abaqus cae noGUI=etapa3_otimizacao.py
echo.
echo === Etapa 3: graficos ===
python etapa3_graficos.py
echo.
echo Terminou. Veja o final do etapa3_log.txt e a pasta figuras_etapa3.
pause
