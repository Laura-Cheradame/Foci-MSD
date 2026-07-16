@echo off
setlocal enabledelayedexpansion
REM ============================================================
REM 06n_run_ilastik_batch_nucleoli.bat
REM ------------------------------------------------------------
REM Purpose : Batch-applies the 4-class ilastik model (foci /
REM           nucleoplasm / out_of_nuclei / nucleoli) to the same
REM           single-channel 53BP1 crops used for foci detection
REM           (output of 05_extract_53bp1_for_ilastik.py). Exports
REM           interleaved probability TIFFs to a SEPARATE folder
REM           from the foci probability maps, since this is a
REM           different model with a different class layout.
REM
REM           File lists are processed in chunks of
REM           MAX_FILES_PER_CALL rather than one giant command line
REM           per genotype/class. This matters because Windows caps
REM           a single command line at ~8191 characters - with long
REM           paths, a folder with 60+ files can silently exceed
REM           that limit and fail with no useful error, while
REM           smaller folders in the same run succeed. Chunking
REM           trades a small amount of the "avoid reload overhead"
REM           benefit for correctness regardless of folder size or
REM           how long BASE happens to be on a given machine.
REM
REM Input   : BASE\<genotype>\crops\ilastik_input\<class>\*.tif
REM           (from 05_extract_53bp1_for_ilastik.py - reused as-is)
REM Output  : BASE\<genotype>\crops\probability_nucleolus\   (flat per genotype)
REM
REM Class order in this project (confirm against your ilastik
REM labels, 1-based): 1=foci, 2=nucleoplasm, 3=out_of_nuclei, 4=nucleoli
REM
REM Next    : 08n_track_nucleoli.py
REM Run in  : Windows command prompt
REM ============================================================

REM ---- PATH CONFIG ---------------------------------------------
REM No hardcoded paths: each value is taken from an environment
REM variable if set (useful for unattended/scripted runs), otherwise
REM the script prompts for it interactively.
REM   PIPELINE_BASE           - Automated Analysis Results base folder
REM   ILASTIK_EXE             - full path to ilastik.exe
REM   ILASTIK_NUCLEOLI_PROJECT - full path to the 4-class .ilp project file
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

if "%ILASTIK_NUCLEOLI_PROJECT%"=="" (
    set /p ILP="Enter path to the nucleoli (4-class) .ilp project file: "
) else (
    set ILP=%ILASTIK_NUCLEOLI_PROJECT%
)

REM Quote in case paths contain spaces (e.g. "Program Files").
set ILASTIK="%ILASTIK%"
set ILP="%ILP%"

REM ---- PARAMETERS ------------------------------------------------
set LAZYFLOW_THREADS=8
set LAZYFLOW_TOTAL_RAM_MB=8000

REM Max files per ilastik invocation. 40 is a conservative default for
REM typical path lengths (~130 chars/file quoted) - keeps a full batch
REM comfortably under the ~8191-char command line limit even with
REM executable/project/output-format overhead included. Lower this if
REM BASE is even longer on another machine.
set MAX_FILES_PER_CALL=40

for %%G in (WT KO) do (
    set OUTDIR=!BASE!\%%G\crops\probability_nucleolus
    if not exist "!OUTDIR!" mkdir "!OUTDIR!"

    for %%C in (G1 S_G2) do (
        set INDIR=!BASE!\%%G\crops\ilastik_input\%%C

        set FILELIST=
        set /a FILECOUNT=0
        set /a BATCHNUM=0

        for %%f in ("!INDIR!\*.tif") do (
            set FILELIST=!FILELIST! "%%f"
            set /a FILECOUNT+=1
            if !FILECOUNT! GEQ %MAX_FILES_PER_CALL% (
                set /a BATCHNUM+=1
                echo === Processing %%G / %%C  batch !BATCHNUM!  ^(!FILECOUNT! files^)  nucleoli model ===
                %ILASTIK% --headless --project=%ILP% --export_source="Probabilities" --output_format="multipage tiff" --output_filename_format="!OUTDIR!\{nickname}_Probabilities.tif" --input_axes="tyx" !FILELIST!
                set FILELIST=
                set /a FILECOUNT=0
            )
        )

        if defined FILELIST (
            set /a BATCHNUM+=1
            echo === Processing %%G / %%C  batch !BATCHNUM!  ^(!FILECOUNT! files, remainder^)  nucleoli model ===
            %ILASTIK% --headless --project=%ILP% --export_source="Probabilities" --output_format="multipage tiff" --output_filename_format="!OUTDIR!\{nickname}_Probabilities.tif" --input_axes="tyx" !FILELIST!
        )

        if !BATCHNUM! EQU 0 (
            echo === No files found for %%G / %%C - skipping ===
        )
    )
)

echo === Done. Nucleoli probability maps in: !BASE!\WT\crops\probability_nucleolus and !BASE!\KO\crops\probability_nucleolus ===
pause
