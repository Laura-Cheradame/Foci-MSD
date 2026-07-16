@echo off
setlocal enabledelayedexpansion
REM ============================================================
REM 06_run_ilastik_batch.bat
REM ------------------------------------------------------------
REM Purpose : Batch-applies the trained ilastik pixel classification
REM           model to all single-channel 53BP1 crops and exports
REM           interleaved probability TIFFs. Loops over genotype
REM           (WT/KO) x class (G1/S_G2) subfolders. Within each
REM           subfolder, ALL files are passed to ONE ilastik
REM           invocation instead of one invocation per file - this
REM           avoids repeated project/classifier reload overhead,
REM           which dominates wall-clock time for small crops.
REM
REM Input   : BASE\<genotype>\crops\ilastik_input\<class>\*.tif
REM Output  : BASE\<genotype>\crops\probability\   (flat per genotype)
REM Next    : 07_QC_review_foci_thresholds.py
REM Run in  : Windows command prompt
REM ============================================================

REM ---- PATH CONFIG ---------------------------------------------
REM No hardcoded paths: each value is taken from an environment
REM variable if set (useful for unattended/scripted runs), otherwise
REM the script prompts for it interactively.
REM   PIPELINE_BASE       - Automated Analysis Results base folder
REM   ILASTIK_EXE         - full path to ilastik.exe
REM   ILASTIK_PROJECT     - full path to the .ilp project file
if "%PIPELINE_BASE%"=="" (
    set /p BASE="Enter path to the Automated Analysis Results base folder: "
) else (
    set BASE=%PIPELINE_BASE%
)

if "%ILASTIK_EXE%"=="" (
    set /p ILASTIK="Enter path to ilastik.exe: "
) else (
    set ILASTIK=%ILASTIK_EXE%
)

if "%ILASTIK_PROJECT%"=="" (
    set /p ILP="Enter path to the ilastik .ilp project file: "
) else (
    set ILP=%ILASTIK_PROJECT%
)

REM Quote in case paths contain spaces (e.g. "Program Files").
set ILASTIK="%ILASTIK%"
set ILP="%ILP%"

REM ---- PARAMETERS ------------------------------------------------
REM Optional: raise thread count / RAM budget available to lazyflow.
REM Defaults are conservative; bump these if your machine has headroom.
set LAZYFLOW_THREADS=8
set LAZYFLOW_TOTAL_RAM_MB=8000

for %%G in (WT KO) do (
    set OUTDIR=!BASE!\%%G\crops\probability
    if not exist "!OUTDIR!" mkdir "!OUTDIR!"

    for %%C in (G1 S_G2) do (
        set INDIR=!BASE!\%%G\crops\ilastik_input\%%C

        REM Build one file list for this genotype/class combo
        set FILELIST=
        for %%f in ("!INDIR!\*.tif") do (
            set FILELIST=!FILELIST! "%%f"
        )

        if defined FILELIST (
            echo === Processing %%G / %%C  single-call batch ===
            %ILASTIK% --headless --project=%ILP% --export_source="Probabilities" --output_format="multipage tiff" --output_filename_format="!OUTDIR!\{nickname}_Probabilities.tif" --input_axes="tyx" !FILELIST!
        ) else (
            echo === No files found for %%G / %%C - skipping ===
        )
    )
)

echo === Done. Probability maps in: !BASE!\WT\crops\probability and !BASE!\KO\crops\probability ===
pause
