# loading packages for easier install on new machine
# may need to renv this in the future
requiredPackages <- c(
    'tuneR',
    'fftw',
    'PAMmisc',
    'ggplot2',
    'PAMscapes',
    'signal',
    'lubridate',
    'shiny',
    'dplyr',
    'DT',
    # 'future.apply'
    # 'patchwork',
    'ncdf4',
    'readxl',
    'xml2',
    'PAMpal',
    'httr',
    'rjson',
    'audio'
)
for(p in requiredPackages) {
    if(!require(p, character.only=TRUE)) {
        install.packages(p)
        library(p, character.only = TRUE)
    }
}

processQAQCLog <- function(x, tolWindow=c(60, 120), nSpectrograms=0, rerun=TRUE, autosave=TRUE, log=TRUE,
                           doClipping=FALSE, minHoursApart=2, vdat=NULL, tempOnly=FALSE) {
    baseDir <- NA
    if(is.character(x)) {
        if(dir.exists(x)) {
            baseDir <- x
        } else if(file.exists(x)) {
            baseDir <- dirname(x)
        } else {
            stop('Path ', x, ' does not exist')
        }
        if(isTRUE(autosave)) {
            on.exit(saveQLog(x, baseDir, update = 'new'))
        }
        if(is.null(vdat)) {
            vdat <- file.path(baseDir, 'vdat.exe')
        }
        x <- readQLog(x)
    }
    if(!isQaqcLog(x)) {
        stop('This is not in the expected QAQC Log format')
    }
    if(!is.null(vdat) &&
       file.exists(vdat)) {
        vdat_ok <- suppressWarnings(system2(path.expand(vdat), args = "--version", stdout = FALSE, stderr = FALSE))
        if(vdat_ok != 0) {
            tmpdir <- tempdir()
            newvdat <- file.path(tmpdir, 'vdat.exe')
            file.copy(from=vdat, to=newvdat)
            vdat <- newvdat
            on.exit(unlink(newvdat), add=TRUE)
        }
    }
    
    x$qaqcStatus <- checkValidStatus(x$qaqcStatus)
    toRun <- x$qaqcStatus %in% c('NoQAQC', 'TimeChecked', 'ClipOnly')
    noBase <- is.na(x$qaqcBaseDir) | is.na(x$projectBaseDir)
    # no need to save any updates when only doing temp updates
    # make sure everything else also lines up
    if(isTRUE(tempOnly)) {
        autosave <- FALSE
        doClipping <- FALSE
        log <- FALSE
        doClipping <- FALSE
        nSpectrograms <- 0
        # rerun <- TRUE
        noBase <- is.na(x$projectBaseDir) # dont care about qaqc
    }
    if(any(noBase)) {
        warning(sum(noBase), ' projects (', printN(x$projectName[noBase]),
                ') are missing project or QAQC base directory, must be remapped',
                ' with "addNefscDirs"')
        toRun <- toRun & !noBase
    }
    if(!any(toRun)) {
        message('No more projects to run QAQC on!')
        return(x)
    }
    if(!all(dir.exists(unique(x$projectBaseDir[toRun])))) {
        stop('Base recording directories do not exist - check path or remap')
    }
    if(isFALSE(tempOnly) && !all(dir.exists(unique(x$qaqcBaseDir[toRun])))) {
        stop('Base QAQC directories do no exist - check path or remap')
    }
    
    pb <- txtProgressBar(min=0, max=sum(toRun), style=3)
    ix <- 0
    noOut <- character(0)
    badOut <- character(0)
    noSens <- character(0)
    missSens <- character(0)
    noTime <- character(0)
    badTime <- character(0)
    evalWarn <- character(0)
    noRerun <- character(0)
    numTempOnly <- 0
    badTempOnly <- character(0)
    for(i in which(toRun)) {
        # First check conditions for skipping ####
        if(is.na(x$qaqcDir[i]) &&
           isFALSE(tempOnly)) {
            noOut <- c(noOut, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        outPath <- file.path(x$qaqcBaseDir[i], x$qaqcDir[i])
        if(!dir.exists(outPath) && isFALSE(tempOnly)) {
            badOut <- c(badOut, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(is.na(x$sensitivity[i]) &&
           (is.null(x$calibration[i]) | is.na(x$calibration[i]))) {
            noSens <- c(noSens, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        
        # if(grepl('[Ss]ound[Tt]rap\\s*500', x$deviceName[i]) &&
        if(!is.na(x$sensitivity[i]) &&
           length(strsplit(x$sensitivity[i], ',')[[1]]) == 1 &&
           abs(as.numeric(x$sensitivity[i])) < 10) {
            missSens <- c(missSens, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(is.na(x$usableStart[i]) || is.na(x$usableEnd[i])) {
            noTime <- c(noTime, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(is.na(parseQDate(x$usableStart[i])) || is.na(parseQDate(x$usableEnd[i]))) {
            badTime <- c(badTime, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(!is.null(x$calibration[i]) &&
           !is.na(x$calibration[i]) &&
           is.character(x$calibration[i]) &&
           !file.exists(x$calibration[i]) &&
           isFALSE(tempOnly)) {
            outPathFiles <- list.files(outPath, full.names=TRUE, recursive=FALSE)
            possCal <- grepl(basename(x$calibration[i]), outPathFiles)
            if(any(possCal)) {
                x$calibration[i] <- outPathFiles[possCal]
            }
        }
        
        thisName <- paste0(x$projectName[i], '_', x$deviceId[i])
        qOutputFile <- file.path(outPath, 'QAQC_Output', paste0(thisName, '_QAQCData.csv'))
        if(isFALSE(rerun) && 
           dir.exists(file.path(outPath, 'QAQC_Output')) &&
           file.exists(qOutputFile) &&
           isFALSE(tempOnly)) { # dont full skip if trying tempOnly
            noRerun <- c(noRerun, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        hasTemp <- !is.na(x$tempDir[i]) &&
            dir.exists(file.path(x$tempBaseDir[i], x$tempDir[i]))
        if(isTRUE(tempOnly) && isFALSE(hasTemp)) {
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            badTempOnly <- c(badTempOnly, x$projectName[i])
            next
        }
        isSoundtrap <- grepl('soundtrap', tolower(x$deviceName[i]))
        if(hasTemp) {
            thisTempDir <- file.path(x$tempBaseDir[i], x$tempDir[i])
        }
        hasDeployments <- !is.na(x$deploymentDate[i]) && !is.na(x$recoveryDate[i])
        if(hasDeployments) {
            deploymentDate <- as.Date(x$deploymentDate[i], format = "%Y-%m-%d")
            if(is.na(deploymentDate)) {
                deploymentDate <- as.Date(x$deploymentDate[i], format = "%m/%d/%Y")
            }
            thirdDay <- deploymentDate + 2 # to allow of logger acclimating
            recoveryDate <-  as.Date(x$recoveryDate[i], format = "%Y-%m-%d")
            if(is.na(recoveryDate)) {
                recoveryDate <- as.Date(x$recoveryDate[i], format = "%m/%d/%Y")
            }
            secondLastDay <- recoveryDate - 1
        }
        hasVemco <- !is.na(x$teleDir[i]) && 
            dir.exists(file.path(x$teleBaseDir[i], x$teleDir[i]))
        
        if(isTRUE(tempOnly) && isFALSE(hasDeployments)) {
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            badTempOnly <- c(badTempOnly, x$projectName[i])
            next
        }
        
        if(isFALSE(rerun) && isTRUE(tempOnly)) {
            skipVem <- isFALSE(hasVemco) || any(grepl('_Filtered_VEMCO_Temp_data.csv', list.files(thisTempDir)))
            skipST <- isFALSE(isSoundtrap) || file.exists(file.path(thisTempDir, paste0(thisName, '_Filtered_ST_Temp_data.csv')))
            if(isTRUE(skipVem) && isTRUE(skipST)) {
                ix <- ix + 1
                setTxtProgressBar(pb, value=ix)
                next
            }
        }
        # Then try running the eval code ####
        # This saves outputs in outDir if its not NULL
        subPattern <- if(is.na(x$deviceId[i])) {
            NULL
        } else {
            paste0('^', x$deviceId[i])
        }
        evalOut <- file.path(outPath, 'QAQC_Output')
        if(isTRUE(tempOnly)) {
            evalOut <- NULL
        }
        tryEvalDep <- try(evaluateDeployment(
            dir=file.path(x$projectBaseDir[i], x$projectDir[i]),
            excludeDirs=c('Post_Retrieval_Data', 'Pre_Deployment_Data'),
            sensitivity=x$sensitivity[i],
            calibration=x$calibration[i],
            sampleWindow=tolWindow,
            timeRange=parseQDate(c(x$usableStart[i], x$usableEnd[i])),
            minHoursApart=minHoursApart,
            name=thisName,
            subPattern=subPattern,
            log=log,
            nSpectrograms=nSpectrograms,
            outDir=evalOut,
            tempOnly=tempOnly,
            progress=FALSE,
            doClipping=doClipping
        ))
        if(isTRUE(log)) {
            logFile <- file.path(outPath, 'QAQC_Output', paste0(thisName, '_EvaluateRecorder_LogFile.txt'))
            f <- file(logFile)
            logLines <- readLines(f, warn=FALSE)
            close(f)
            startIx <- grepl('^Starting deployment evaluation', logLines)
            startIx <- max(which(startIx))
            logLines <- logLines[startIx:length(logLines)]
            hasWarn <- grepl('^Warning in', logLines)
            if(any(hasWarn)) {
                evalWarn <- c(evalWarn, x$projectName[i])
            }
        }
        if(is.null(tryEvalDep)) {
            warning('Error running project ', x$projectName[i],
                    ', check log for cause.')
            ix <- ix +1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(inherits(tryEvalDep, 'try-error')) {
            warning('Error running project ', x$projectName[i],
                    ': ', attr(tryEvalDep, 'condition')$message)
            ix <- ix +1
            setTxtProgressBar(pb, value=ix)
            next
        }
        # ST Temperature parts ####
        # only try temperature stuff if its an ST
        
        if(isSoundtrap) {
            if(!hasTemp) {
                warning('No valid temperature directory provided, separate Soundtrap temperature log',
                        ' will not be saved for project ', thisName)
            } else if('temp' %in% names(tryEvalDep) &&
                      !all(is.na(tryEvalDep$temp))) {
                stTempFile <- file.path(thisTempDir, paste0(thisName, '_ST_Internal_temp.csv'))
                stTempData <- distinct(tryEvalDep[c('UTC', 'temp')])
                names(stTempData) <- c('Datetime_UTC', 'Internal_temp_C')
                stTempData$Datetime_UTC <- format(stTempData$Datetime_UTC, format='%m-%d-%Y_%H:%M:%S')
                if(hasDeployments) {
                    filtTempData <- filterTempData(stTempData, 
                                                   dateCol='Datetime_UTC',
                                                   format='%m-%d-%Y',
                                                   start=thirdDay, end=secondLastDay)
                    if(nrow(filtTempData) == 0) {
                        warning('No Soundtrap temperature data remaining after date filtering ',
                                ' for project ', thisName)
                    } else {
                        filtTempFile <- file.path(thisTempDir, paste0(thisName, '_Filtered_ST_Temp_data.csv'))
                        if(isTRUE(rerun) || !file.exists(filtTempFile)) {
                            write.csv(filtTempData, file=filtTempFile, row.names=FALSE)
                            if(isTRUE(tempOnly)) {
                                numTempOnly <- numTempOnly + 1
                            }
                        }
                    }
                }
                if(isTRUE(rerun) || !file.exists(stTempFile)) {
                    write.csv(stTempData, file=stTempFile, row.names=FALSE)
                    if(isTRUE(tempOnly)) {
                        numTempOnly <- numTempOnly + 1
                    }
                }
            }
        }
        # Vemco Temperatuer ####
        if(!hasVemco) {
            warning('No valid VEMCO directory provided, separate VEMCO temperature file',
                    ' will not be saved for project ', thisName)
        }
        if(hasVemco && !hasTemp) {
            warning('No valid temperature directory provided, cannot create VEMCO temperature',
                    ' file for project ', thisName)
        }
        if(hasVemco && hasTemp && !hasDeployments) {
            warning('Deployment or recording time is missing, cannot filter VEMCO temperature',
                    ' file for project ', thisName)
        }
        if(hasVemco && hasTemp && hasDeployments) {
            vemDir <- file.path(x$teleBaseDir[i], x$teleDir[i])
            vemcoData <- readVemcoFolder(vemDir, vdat_exe=vdat)
            if(is.null(vemcoData)) {
                warning('Could not read VEMCO data from directory, VEMCO CSV file',
                        ' will not be saved for project ', thisName)
            }
            if(!is.null(vemcoData) &&
               nrow(vemcoData) > 0) {
                vemId <- vemcoData$id[1]
                vemcoData$id <- NULL
                vemName <- gsub(x$deviceId[i], vemId, thisName)
                vemTempFile <- file.path(thisTempDir, paste0(vemName, '_Filtered_VEMCO_Temp_data.csv'))
                vemTempData <- distinct(vemcoData)
                vemTempData <- filterTempData(vemTempData, dateCol='Time_UTC', 
                                              start=thirdDay, end=secondLastDay)
                if(nrow(vemTempData) == 0) {
                    warning('No VEMCO temperature data remaining after date filtering ',
                            'for project ', thisName)
                } else {
                    vemTempData$Time_UTC <- format(vemTempData$Time_UTC, format='%Y-%m-%d %H:%M:%S')
                    if(isTRUE(rerun) || !file.exists(vemTempFile)) {
                        write.csv(vemTempData, file=vemTempFile, row.names=FALSE)
                        if(isTRUE(tempOnly)) {
                            numTempOnly <- numTempOnly + 1
                        }
                    }
                }
            }
        }
        if(isFALSE(tempOnly)) {
            x$qaqcStatus[i] <- 'QAQCRun'
        }
        ix <- ix +1
        setTxtProgressBar(pb, value=ix)
    }
    if(length(noOut) > 0) {
        warning('Output directory for project(s) ', printN(noOut, Inf),
                ' does not exist')
    }
    if(length(badOut) > 0) {
        warning('Output directory for project(s) ', printN(badOut, Inf),
                ' does not exist (check base directory)')
    }
    if(length(noSens) > 0) {
        warning('No sensitivity value for project(s) ', printN(noSens, Inf),
                ' could not run QAQC')
    }
    if(length(missSens) > 0) {
        warning('Soundtrap500 appears to be missing hydrophone sensitivity ',
                'in project(s) ', printN(missSens, Inf), ', could not run QAQC')
    }
    if(length(noTime) > 0) {
        warning('Usable start or end times are not entered for project(s) ',
                printN(noTime, Inf), ', could not run QAQC')
    }
    if(length(badTime) > 0) {
        warning('Usable start or end times could not be parsed for project(s) ',
                printN(badTime, Inf), ', could not run QAQC')
    }
    if(length(noRerun) > 0) {
        warning('QAQC outputs for project(s) ', printN(noRerun, Inf), ' already exist and ',
                'rerun=FALSE, they will not be created again.')
    }
    if(length(evalWarn) > 0) {
        warning('Warning occurred when running project(s) ', printN(evalWarn, Inf),
                ', check the log file for details.')
    }
    if(numTempOnly > 0) {
        warning('Created ', numTempOnly, ' temperature CSV files')
    }
    if(length(badTempOnly) > 0) {
        warning('Temperature data skipped for project(s) ',
                printN(badTempOnly, Inf))
    }
    x
}

# subPattern is used when multiple device IDs were prsent in same main
# folder so that they can be processed separately

# add option that dir can be multiple if XML and wav not same main folder
evaluateDeployment <- function(dir, 
                               excludeDirs=c('Post_Retrieval_Data', 'Pre_Deployment_Data'),
                               sampleWindow=c(60, 120),
                               channel=NULL,
                               sensitivity=-174.2,
                               calibration=NA,
                               timeRange=NULL,
                               minHoursApart=2,
                               name=NULL,
                               subPattern=NULL,
                               outDir=NULL,
                               nSpectrograms=0,
                               specLength=30,
                               panelLength=5,
                               log=FALSE,
                               tempOnly=FALSE,
                               progress=TRUE,
                               doClipping=FALSE) {
    if(!dir.exists(dir)) {
        warning('Folder ', dir, ' does not exist')
        return(NULL)
    }
    if(!is.null(outDir) && !dir.exists(outDir)) {
        dir.create(outDir)
    }
    if(is.null(outDir) && isTRUE(log)) {
        warning('Cannot create log file when outDir is NULL')
        log <- FALSE
    }
    procStart <- Sys.time()
    on.exit({
        procEnd <- Sys.time()
        timeMin <- as.numeric(difftime(procEnd, procStart, units='mins'))
        cat('Project', name, 'processed in', round(timeMin, 1), 'minutes\n')
    })
    if(log) {
        logName <- paste0(name, '_EvaluateRecorder_LogFile.txt')
        logCon <- file(file.path(outDir, logName), open='at')
        sink(file=logCon, type='message')
        sink(file=logCon, type='output')
        ow <- getOption('warn')
        options(warn=1)
        on.exit({
            options(warn=ow)
            sink()
            sink(type='message')
            close(logCon)
        },
        add=TRUE, after=TRUE)
        cat('\n------------------------------------------\n')
        cat('Starting deployment evaluation at',
            format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
        cat('------------------------------------------\n')
        cat('Analysis files saved to', outDir, '\n---\n')
        cat('Analyzing files in', dir, '\n---\n')
        cat('Analyzing project', name, '\n---\n')
    }
    dirName <- basename(dir)
    # wav, log.xml, csv&tf&nc are for maybe calibration
    exts <- '\\.wav|\\.log\\.xml|\\.nc|\\.tf|\\.csv'
    # only going down one subfolder
    subDirs <- list.dirs(dir, full.names=TRUE, recursive=FALSE)
    # sometimes we split into FPOD/ST directories first
    hasST <- any(grepl('_ST$', subDirs))
    hasFPOD <- any(grepl('_FPOD$', subDirs))
    if(hasST && hasFPOD) {
        dir <- grep('_ST$', subDirs, value=TRUE)
        subDirs <- list.dirs(dir, full.names=TRUE, recursive=FALSE)
    }
    if(length(subDirs) == 1) {
        oneMore <- list.dirs(subDirs, full.names=TRUE, recursive=FALSE)
        if(length(oneMore) != 0) {
            subDirs <- oneMore
        }
    }
    keepDirs <- rep(TRUE, length(subDirs))
    for(e in excludeDirs) {
        keepDirs <- keepDirs & !grepl(e, basename(subDirs), ignore.case=TRUE)
    }
    subDirs <- subDirs[keepDirs]
    if(!is.null(subPattern)) {
        keepSub <- grepl(subPattern, basename(subDirs))
        if(!any(keepSub)) {
            warning('subPattern ', subPattern, ' did not match any subfolders',
                    ' in folder ', dir, immediate.=TRUE)
            keepSub <- rep(TRUE, length(keepSub))
        }
        subDirs <- subDirs[keepSub]
    }
    # subDirs <- subDirs[!basename(subDirs) %in% excludeDirs]
    # list files from both base and sub dirs 
    allFiles <- unlist(lapply(c(dir, subDirs), function(x) {
        list.files(x, pattern=exts, full.names=TRUE, recursive=FALSE)
    }))
    isWav <- grepl('\\.wav$', allFiles)
    if(!any(isWav)) {
        warning('No wav files found in folder ', dir, immediate. = TRUE)
        return(NULL)
    }
    wavFiles <- allFiles[isWav]
    wavBase <- unique(dirname(wavFiles))
    # fix case when UTC+4 and UTC folders exist keep only UTC
    if(length(wavBase) > 1 &&
       all(grepl('UTC', wavBase))) {
        keepBase <- grepl('UTC$', wavBase)
        if(any(keepBase)) {
            wavBase <- wavBase[keepBase]
            wavFiles <- wavFiles[dirname(wavFiles) %in% wavBase]
        }
    }
    # troubleshooting section
    if(length(wavBase) > 1) {
        msg <- paste0('More than 1 folder of wav files was found within ', dir,
                      ', use "subPattern" and/or "excludeDirs" to remove unnecessary',
                      ' folders for this deployment.')
        msg <- paste0(msg, '\nwavBase: ', printN(wavBase, 10))
        msg <- paste0(msg, '\nsubDirs: ', printN(basename(subDirs), 10))
        msg <- paste0(msg, '\nexcludeDirs: ', printN(excludeDirs, 10))
        if(!is.null(subPattern)) {
            msg <- paste0(msg, '\nsubPattern: ', subPattern)
        }
        warning(msg, immediate.=TRUE)
        return(NULL)
    }
    # checkHoursApart <- markHoursApart(wavFiles, hours=minHoursApart, ignoreClipping=TRUE)
    # wavFiles <- wavFiles[checkHoursApart]
    isLog <- grepl('\\.log\\.xml', allFiles)
    if(!any(isLog) &&
       isTRUE(tempOnly)) {
        if(log) {
            cat('No Soundtrap log files to process\n')
        }
        return(NULL)
    }
    logFiles <- allFiles[isLog]
    wavTimes <- wavToTime(wavFiles)
    if(anyNA(wavTimes)) {
        warning('Could not parse times from ', sum(is.na(wavTimes)), 
        ' wav files (', printN(basename(wavFiles[is.na(wavTimes)])), 
        '), check files for posible typos')
    }
    if(isTRUE(doClipping) &&
       is.null(timeRange)) {
        warning('Cannot clip files without "timeRange" values', immediate.=TRUE)
        doClipping <- FALSE
    }
    if(!is.null(timeRange) && isFALSE(tempOnly)) {
        clipStart <- timeRange[1]
        clipEnd <- timeRange[2]
        startWav <- which.min(wavTimes)
        diffStart <- as.numeric(difftime(wavTimes[startWav], clipStart, units='secs'))
        if(abs(diffStart) < 1) {
            clipStart <- NULL
        }
        if(diffStart < -1 && isFALSE(doClipping)) {
            warning('Appears Clipping has not happened - first wav file (',
                    basename(wavFiles[startWav]), ') is ', abs(diffStart),
                    ' seconds before expected start time', immediate. = TRUE)
            return(NULL)
        }
        endWav <- which.max(wavTimes)
        endHeader <- fastReadWave(wavFiles[endWav], header=TRUE)
        endTime <- wavTimes[endWav] + endHeader$samples / endHeader$sample.rate
        diffEnd <- as.numeric(difftime(clipEnd, endTime, units='secs'))
        if(abs(diffEnd) < 1) {
            clipEnd <- NULL
        }
        if(diffEnd < -1 && isFALSE(doClipping)) {
            warning('Appears Clipping has not happened - last wav file (',
                    basename(wavFiles[endWav]), ') is ', abs(diffEnd),
                    ' seconds after expected end time', immediate. = TRUE)
            return(NULL)
        }
        if(is.null(clipStart) && is.null(clipEnd)) {
            doClipping <- FALSE
        }
        if(isTRUE(doClipping)) {
            clipFiles <- clipStartEnd(wavBase, clipStart, clipEnd, outDir=wavBase)
            if(all(is.null(clipFiles))) {
                warning('Clipping attempted but was not successful. Issues must be resolved before',
                        ' QAQC can be completed.', immediate.=TRUE)
            } else {
                warning('Clipped start/end to create files: ', paste0(basename(clipFiles), collapse=', '),
                        '\nRemainder of QAQC cannot be completed until files are manually moved.', immediate. = TRUE)
            }
            return(NULL)
        }
    }
    
    if(is.na(sensitivity) && is.null(calibration)) {
        warning('Must provide sensitivity or frequency-dependent calibration (or both)', immediate.=TRUE)
        return(NULL)
    }
    if(is.na(sensitivity) && !is.null(calibration)) {
        warning('Sensitivity value not provided with calibration, assumed to be 0')
        sensitivity <- 0
    }
    if(!is.null(calibration) &&
       !is.na(calibration) &&
       is.character(calibration) &&
       !file.exists(calibration)) {
        isCal <- grepl(basename(calibration), allFiles)
        if(!any(isCal)) {
            warning('Calibration file ', calibration, ' could not be found', immediate.=TRUE)
            return(NULL)
        }
        calibration <- allFiles[isCal][1]
    }
    # IF st log files exist add the batt/temp data
    if(any(isLog)) {
        if(log) {
            cat('---', format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
            cat('Analyzing Soundtrap log files for Temperature and Voltage\n')
        }
        wavDf <- data.frame(UTC = wavTimes)
        logQaqc <- processSoundtrapLogs(logFiles)
        wavDf <- PAMpal::timeJoin(wavDf,
                                  # rename(logQaqc, 'UTC' = 'startUTC')[c('UTC', 'intBatt', 'extBatt', 'temp')],
                                  distinct(rename(logQaqc, 'UTC' = 'fileTime')[c('UTC', 'intBatt', 'extBatt', 'temp')]),
                                  interpolate=FALSE)
        # logs may not match first and last wav files bc they can be chopped, correct
        # firstIn <- wavDf$UTC[1] >= logQaqc$startUTC & wavDf$UTC[1] <= logQaqc$endUTC
        startEndDiff <- as.numeric(difftime(logQaqc$endUTC, logQaqc$startUTC, units='secs'))
        logQaqc$startUTC <- logQaqc$fileTime
        logQaqc$endUTC <- logQaqc$startUTC + startEndDiff
        # firstIn <- wavDf$UTC[1] >= logQaqc$startUTC
        firstIn <- wavTimes[1] >= logQaqc$startUTC
        firstIn <- max(which(firstIn))
        # lastIn <- wavDf$UTC[nrow(wavDf)] >= logQaqc$startUTC & wavDf$UTC[nrow(wavDf)] <= logQaqc$endUTC
        # lastIn <- wavDf$UTC[nrow(wavDf)] <= logQaqc$endUTC
        lastIn <- wavTimes[length(wavTimes)] <= logQaqc$endUTC
        lastIn <- min(which(lastIn))
        wavDf$intBatt[1] <- logQaqc$intBatt[firstIn]
        wavDf$intBatt[nrow(wavDf)] <- logQaqc$intBatt[lastIn]
        wavDf$extBatt[1] <- logQaqc$extBatt[firstIn]
        wavDf$extBatt[nrow(wavDf)] <- logQaqc$extBatt[lastIn]
        wavDf$temp[1] <- logQaqc$temp[firstIn]
        wavDf$temp[nrow(wavDf)] <- logQaqc$temp[lastIn]
        
        if(!is.null(outDir)) {
            tvPlot <- plotQAQCTV(wavDf, title=name) + 
                theme(plot.title = element_text(hjust = 0.5))
            ggsave(filename=file.path(outDir, paste0(name, '_TempVoltPlot.png')),
                   plot=tvPlot, width=3e3, height=2e3, units='px')
        }
        if(isTRUE(tempOnly)) {
            if(!is.null(name)) {
                wavDf$projectName <- name
            }
            if(log) {
                cat('------------------------------------------\n')
                cat('Evaluation finished without issue on',
                    format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
                cat('------------------------------------------\n')
            }
            return(wavDf)
        }
    }
    if(log) {
        cat('Calculating TOLs from', sampleWindow[1], 'to', sampleWindow[2],
            'for', length(wavFiles), 'files', '\n')
        cat('---\n')
        cat('Total calibration correction of recorder and hydrophone entered as',
            sensitivity, 'dB', '\n---\n')
        if(is.null(calibration) || is.na(calibration)) {
            cat('No frequency-dependent calibration applied', '\n---\n')
        } else if(is.character(calibration)) {
            cat('Applying frequency-dependent calibration from file',
                calibration, '\n')
        } else {
            cat('Applying frequency-dependent calibration\n')
        }
    }
    wavQaqc <- evaluateWavFiles(wavFiles,
                                sampleWindow=sampleWindow,
                                octave='tol',
                                channel=channel,
                                plot=FALSE,
                                calibration=calibration,
                                sensitivity=sensitivity,
                                minHoursApart=minHoursApart,
                                progress=progress
    )
    if(!is.null(name)) {
        wavQaqc$projectName <- name
    }
    if(!is.null(outDir)) {
        tolPlot <- plotQAQCTol(wavQaqc, dbRange=c(50, 140), freqMin=30, title=name) + 
            theme(plot.title = element_text(hjust = 0.5))
        ggsave(filename=file.path(outDir, paste0(name, '_TOLPlot.png')),
               plot=tolPlot, width=4e3, height=3e3, units='px')
        
        gapPlot <- plotQAQCGap(wavQaqc, title=name) + 
            theme(plot.title = element_text(hjust = 0.5))
        ggsave(filename=file.path(outDir, paste0(name, '_GapPlot.png')),
               plot=gapPlot, width=3e3, height=4e3, units='px')
        if(!is.na(calibration)) {
            calPoints <- checkCalibration(calibration)
            freqs <- seq(from=min(calPoints$frequency), to=max(calPoints$frequency), by=1)
            calSmooth <- data.frame(frequency=freqs, 
                                    gain=signal::interp1(calPoints$frequency, calPoints$gain, xi=freqs, method='pchip'))
            logFreq <- floor(range(log10(freqs)))
            logBreaks <- 10^((logFreq[1]):(logFreq[2]))
            calPlot <- ggplot() +
                geom_point(data=calPoints, aes(x=frequency, y=gain)) +
                geom_line(data=calSmooth, aes(x=frequency, y=gain)) +
                scale_x_log10(breaks=logBreaks, labels=scales::trans_format('log10',scales::math_format(10^.x))) +
                ggtitle(name) +
                labs(y='Transfer Function (dB)', x='Frequency (Hz)')
            ggsave(filename=file.path(outDir, paste0(name, '_CalibrationPlot.png')),
                   plot=calPlot, width=3e3, height=2e3, units='px')
        }
    }
    # join with separate log df made earlier
    if(any(isLog)) {
        wavQaqc <- left_join(wavQaqc, wavDf, by='UTC')
    }
    if(!is.null(outDir)) {
        wavQaqc$UTC <- psxTo8601(wavQaqc$UTC)
        write.csv(wavQaqc,
                  file=file.path(outDir, paste0(name, '_QAQCData.csv')), 
                  row.names=FALSE)
        wavQaqc$UTC <- as.POSIXct(wavQaqc$UTC, format='%Y-%m-%dT%H:%M:%SZ', tz='UTC')
    }
    if(log) {
        cat('---', format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
        cat('Generating', nSpectrograms, 'spectrograms\n')
    }
    if(!is.null(outDir) &&
       nSpectrograms > 0) {
        specDir <- file.path(outDir, paste0(name, '_Spectrograms'))
        if(!dir.exists(specDir)) {
            dir.create(specDir)
        }
        toSpec <- rep(NA, nSpectrograms)
        nWavs <- length(wavFiles)
        brks <- ceiling(seq(from=1, to=nWavs+1, length.out=nSpectrograms+1))
        for(i in seq_along(toSpec)) {
            thisSet <- seq(from=brks[i], to=brks[i+1]-1, by=1)
            toSpec[i] <- sample(thisSet, size=1)
        }
        if(toSpec[nSpectrograms] > length(nWavs)) {
            toSpec[nSpectrograms] <- nWavs
        }
        specChannels <- channel
        for(i in seq_along(toSpec)) {
            thisWav <- fastReadWave(wavFiles[toSpec[i]], from=0, to=specLength * 60)
            if(is.null(specChannels)) {
                specChannels <- seq_len(nrow(thisWav))
            }
            baseWav <- gsub('\\.[A-z]{1,4}$', '', basename(wavFiles[toSpec[i]]))
            for(c in specChannels) {
                specName <- paste0(name, '_CH', c)
                thisFile <- paste0(specName, '_', 
                                   'Spectrogram', specLength, 'min_', 
                                   baseWav, '.png')
                trySpec <- try(createSpecImage(thisWav, channel=c, wl=2048, hop=1,
                                               title=paste0(specName, '_', baseWav),
                                               startTime=wavToTime(wavFiles[toSpec[i]]),
                                               panelLength=panelLength, ratio=1,
                                               file=file.path(specDir, thisFile)))
                if(inherits(trySpec, 'try-error')) {
                    warning('Problem with spectrogram for ', baseWav)
                }
            }
        }
    }
    
    if(log) {
        cat('------------------------------------------\n')
        cat('Evaluation finished without issue on',
            format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
        cat('------------------------------------------\n')
    }
    wavQaqc
}

plotQuicklook <- function(qData, dbRange=c(50, 140), freqMin=30, name=NULL) {
    tol <- plotQAQCTol(qData, freqMin=freqMin, dbRange=dbRange)
    gap <- plotQAQCGap(qData)
    if(all(c('temp', 'extBatt') %in% names(qData))) {
        tv <- plotQAQCTV(qData)
    } else {
        tv <- ggplot(data.frame(x=1, y=1, label='No Temp Volt Data')) +
            geom_text(aes(x=x, y=y, label=label)) + 
            theme_void()
    }
    layout <- '
    AB
    CB
    '
    if(is.null(name)) {
        name <- qData$projectName[1]
    }
    (tol + gap + tv) +
        plot_layout(design=layout) +
        plot_annotation(title=name,
                        theme=theme(plot.title=element_text(hjust=.5)))
}

createSpecImage <- function(clip, channel=1, wl=1024, hop=1, 
                            brightness=0, contrast=0, 
                            cmap=gray.colors(64, start=1, end=0),
                            title=NULL,
                            startTime=NULL,
                            panelLength=NULL,
                            file=NULL, ratio=2) {
    gram <- wavToSpecgram(clip[channel, ], sr=clip$rate, wl=wl, hop=hop, axes=TRUE)
    # if making one long plot
    if(is.null(panelLength)) {
        gramToPlot(gram, file=file, startTime=startTime, cmap=cmap, title=title)
        return()
    }
    # otherwise plan the breaking into subplots
    plotIx <- floor(gram$x / panelLength / 60)
    nPlots <- length(unique(plotIx))
    oneWidth <- sum(plotIx == plotIx[1])
    if(!is.null(file)) {
        png(filename=file, width=oneWidth/ratio, height=nPlots * length(gram$y)/ratio, units='px')
        par(mgp=c(3, 2, 0))
        on.exit(dev.off())
    }
    oPar <- par()$mfrow
    par(mfrow=c(nPlots, 1))
    on.exit(par(mfrow=oPar), add=TRUE, after=FALSE)
    
    for(i in unique(plotIx)) {
        thisGram <- gram
        thisGram$mat <- thisGram$mat[plotIx == i, ]
        thisGram$x <- thisGram$x[plotIx == i]
        gramToPlot(thisGram, file=NULL, startTime=startTime, cmap=cmap, title=title, ratio=ratio)
        
    }
}

gramToPlot <- function(x, file=NULL, cmap=gray.colors(64, start=1, end=0), startTime=NULL, title=NULL, ratio=2) {
    q <- c(.01, .99)
    lim <- quantile(x$mat, q, na.rm=TRUE)
    x$mat[x$mat < lim[1]] <- lim[1]
    x$mat[x$mat > lim[2]] <- lim[2]
    x$mat <- x$mat / diff(range(x$mat, na.rm=TRUE)) * 255
    x$mat <- x$mat - min(x$mat, na.rm=TRUE)
    x$mat[x$mat > 255] <- 255
    x$mat[x$mat < 0] <- 0
    if(!is.null(file)) {
        png(filename=file, width=nrow(x$mat)/ratio, height=ncol(x$mat)/ratio, units='px')
        par(mgp=c(3, 2, 0))
        on.exit(dev.off())
    }
    image(x$mat, col = cmap, xaxt='n', yaxt='n',
          useRaster=TRUE,
          breaks=seq(from=0, to=255, length.out=length(cmap)+1),
          ylab='Frequency (kHz)')
    if(!is.null(title)) {
        title(title, cex.main=6/ratio)
    }
    tLabs <- seq(from=floor(min(x$x) / 60), to=ceiling(max(x$x) / 60), by=1)
    tLocs <- (tLabs - floor(min(x$x) / 60)) / ceiling(diff(range(x$x)) / 60)
    if(is.null(startTime)) {
        tLabs <- paste0(tLabs, 'min')
    } else {
        tLabs <- startTime + tLabs * 60
    }
    axis(1, at=tLocs, labels=tLabs, cex.axis=4/ratio)
    yPretty <- pretty(x$y, n=5)
    axis(2, at=(yPretty-min(x$y))/diff(range(x$y)), labels = yPretty, cex.axis=4/ratio)
}

wavToSpecgram <- function(wav, sr=NULL, wl=1024, hop=.5, axes=FALSE, ...) {
    if(hop <= 1) {
        hop <- wl * hop
    }
    window <- signal::hanning(wl)
    planFF <- fftw::planFFT(wl)
    nSlices <- ceiling((length(wav) - wl)/(hop)) + 1
    slices <- try(seq(from=1, by=hop, length.out=nSlices))
    if(inherits(slices, 'try-error')) {
        browser()
    }
    mat <- t(apply(as.matrix(slices), 1, function(s) {
        thisWav <- wav[s:(s+wl-1)]
        thisWav[is.na(thisWav)] <- 0
        thisWav <- thisWav - mean(thisWav)
        if(all(thisWav == 0)) {
            return(rep(NA, wl/2))
        }
        thisGram <- calcSpec(thisWav,sr=sr, window=window, plan=planFF)
        thisGram[, 2]
    }))
    if(!axes) {
        return(mat)
    }
    yAxis <- (1:wl) / wl * sr / 1e3
    xAxis <- (slices-1) / sr
    list(mat=mat, x=xAxis, y=yAxis)
}

calcSpec <- function(wave, window = TRUE, sr, plan=NULL) {
    len <- length(wave)
    halfLen <- len %/% 2
    if(isTRUE(window)) {
        w <- signal::hanning(len)
    } else if(isFALSE(window)) {
        w <- rep(1, length(wave))
    } else if(is.numeric(window)) {
        w <- window
    }
    wave <- wave * w
    if(is.null(plan)) {
        plan <- fftw::planFFT(len)
    }
    FUN <- function(x) {
        result <- Mod(fftw::FFT(x, plan=plan))^2
        result <- 2 * result[1:halfLen]
        result <- result / sum(w)^2
        10*log10(result)
    }
    y <- (1:(len)) / len * sr
    ans <- matrix(NA, nrow=halfLen, ncol=2)
    ans[, 1] <- y[1:halfLen]
    dB <- FUN(wave)
    isInf <- is.infinite(dB)
    if(all(isInf)) {
        return(ans)
    }
    if(any(isInf)) {
        dB[dB == Inf] <- max(dB[!isInf], na.rm=TRUE)
        dB[dB == -Inf] <- min(dB[!isInf], na.rm=TRUE)
    }
    ans[, 2] <- dB[1:halfLen]
    ans
}

isQaqcLog <- function(x) {
    if(is.data.frame(x)) {
        x <- colnames(x)
    }
    all(c('projectBaseDir',
          'projectDir',
          'projectName',
          'sensitivity',
          'calibration',
          'qaqcStatus',
          'qaqcBaseDir',
          'qaqcDir') %in%
            x)
}

readQData <- function(dir, pattern=NULL) {
    subDirs <- list.dirs(dir, recursive=FALSE, full.names=TRUE)
    if('QAQC_Output' %in% basename(subDirs)) {
        dir <- grep('QAQC_Output', subDirs, value=TRUE)
    }
    files <- list.files(dir, recursive=FALSE, full.names=TRUE)
    whichQdata <- grepl('QAQCData.csv', files)
    if(!any(whichQdata)) {
        warning('Cant find QAQCData.csv file')
        return(NULL)
    }
    qFile <- files[whichQdata]
    if(length(qFile) > 1 && !is.null(pattern)) {
        pattMatch <- grepl(pattern, basename(qFile))
        if(sum(pattMatch) == 1) {
            qFile <- qFile[pattMatch]
        }
    }
    if(length(qFile) > 1) {
        warning('Multiple QAQCData.csv files found, loading the first')
        qFile <- qFile[1]
    }
    # readr::read_csv(qFile)
    result <- read.csv(qFile, stringsAsFactors = FALSE)
    result$UTC <- parse_date_time(result$UTC, orders='%Y-%m-%d %H:%M:%S', tz='UTC')
    result
}

evaluateWavFiles <- function(wavFiles, 
                             sampleWindow=c(60, 120),
                             octave=c('tol', 'ol'),
                             plot=TRUE, 
                             channel=NULL, 
                             freqRange=NULL,
                             calibration=NULL,
                             sensitivity=0,
                             minHoursApart=2,
                             n=NULL,
                             progress=TRUE) {
    if(is.null(n)) {
        n <- length(wavFiles)
    }
    if(n < length(wavFiles)) {
        wavFiles <- wavFiles[1:n]
    }
    
    # need to parse wav file times and track
    octaves <- PAMscapes:::getOctaveLevels(match.arg(octave), freqRange=freqRange)
    if(progress) {
        pb <- txtProgressBar(min=0, max=length(wavFiles), style=3)
        ix <- 0
    }
    if(is.character(sensitivity)) {
        sensitivity <- as.numeric(strsplit(sensitivity, ',')[[1]])
    }
    calibration <- checkCalibration(calibration)
    checkHoursApart <- markHoursApart(wavFiles, hours=minHoursApart, ignoreClipping=TRUE)
    maxTries <- 3
    # tol <- future.apply::future_lapply(wavFiles, function(x) {
    tol <- lapply(seq_along(wavFiles), function(ix) {
        x <- wavFiles[ix]
        if(isFALSE(checkHoursApart[ix])) {
            wavHdr <- fastReadWave(x, header=TRUE)
            nfft <- wavHdr$sample.rate
            wavLength <- wavHdr$samples / nfft
            return(list(UTC=wavToTime(x), wavLength=wavLength, file=basename(x)))
        }
        # implement retry on failed read
        for(i in 1:maxTries) {
            wavClip <- NULL
            checkSize <- checkWavSize(x)
            if(checkSize < 0.98) {
                warning('File ', x, ' is shorter than it should be, likely an error during clipping')
                return(list(UTC=wavToTime(x), wavLength=0, file=basename(x)))
            }
            readTry <- try({
                if(packageVersion('PAMmisc') >= '1.12.2') {
                    # wavHdr <- PAMmisc::fastReadWave(x, header = TRUE)
                    # nfft <- wavHdr[[1]] # sample rate
                    # wavLength <- wavHdr[[4]] / nfft # sample length/sample rate
                    # BUG in fastread's header=TRUE leaving conns open
                    wavHdr <- fastReadWave(x, header=TRUE)
                    nfft <- wavHdr$sample.rate
                    wavLength <- wavHdr$samples / nfft
                    # fix if wav not long enough
                    if(wavLength < sampleWindow[2]) {
                        from <- max(wavLength - diff(sampleWindow), 0)
                        to <- min(from + diff(sampleWindow), wavLength)
                    } else {
                        from <- sampleWindow[1]
                        to <- sampleWindow[2]
                    }
                    wavClip <- PAMmisc::fastReadWave(x, from=from, to=to)
                } else {
                    wavHdr <- tuneR::readWave(x, header=TRUE)
                    nfft <- wavHdr$sample.rate
                    wavLength <- wavHdr$samples / nfft
                    if(wavLength < sampleWindow[2]) {
                        from <- max(wavLength - diff(sampleWindow), 0)
                        to <- min(from + diff(sampleWindow), wavLength)
                    } else {
                        from <- sampleWindow[1]
                        to <- sampleWindow[2]
                    }
                    wavClip <- tuneR::readWave(x, from=from, to=to, units='seconds', toWaveMC = TRUE)
                }
            })
            
            # if no error break
            if(!inherits(readTry, 'try-error')) {
                # if this is true, file is bad
                if(length(wavClip) == 0) {
                    warning('File ', x, ' appears to be corrupt (length of 0)')
                    return(list(UTC=wavToTime(x), wavLength=0, file=basename(x)))
                }
                break
            }
            # if errored this many times, its bad
            if(i == maxTries) {
                warning('File ', x, ' could not be read after ', maxTries, ' attempts')
                return(list(UTC=wavToTime(x), wavLength=0, file=basename(x)))
            }
        }
        # this is list of $freq(Hz) $spec (linear)
        if(is.null(channel)) {
            channel <- 1:wavHdr$channels
        }
        if(length(sensitivity) == 1) {
            sensitivity <- rep(sensitivity, length(channel))
        }
        if(length(sensitivity) != length(channel)) {
            stop('Sensitivity must be a single value for all channels, or ',
                 'a separate value for each channel. Improper number of values',
                 ' provided, cannot process TOL')
        }
        result <- vector('list', length=length(channel))
        for(c in seq_along(result)) {
            if(channel[c] > wavHdr$channels) {
                warning('Channel ', channel[c], ' not in file ', x)
                next
            }
            welch <- pwelch(wavClip, nfft=nfft, noverlap=0, demean='long', channel=channel[c])
            # drop 0 freq part
            welch$freq <- welch$freq[-1]
            welch$spec <- welch$spec[-1]
            # apply calibration - sens only, or sens + transfer function
            
            calValues <- sensitivity[c]
            
            if(!is.null(calibration)) {
                calValues <- calValues + 
                    signal::interp1(calibration$frequency, calibration$gain, xi=welch$freq, method='pchip')
            }
            welch$spec <- 10*log10(welch$spec) - calValues
            welch$spec <- 10^(welch$spec / 10)
            
            tolBins <- cut(welch$freq, octaves$limits, octaves$labels)
            tolVals <- lapply(split(welch$spec, tolBins, drop=TRUE), function(p) {
                10*log10(sum(p))
            })
            time <- wavToTime(x)
            tolVals$UTC <- time
            tolVals$wavLength <- wavLength
            tolVals$file <- basename(x)
            tolVals$channel <- channel[c]
            result[[c]] <- tolVals
        }
        # channel %in% 1:wavHdr$channels
        result <- bind_rows(result)
        if(progress) {
            ix <<- ix + 1
            setTxtProgressBar(pb, value=ix)
        }
        result
    })
    # this gets borked for multi channel,
    # but UTC = wavToTime(wavFiles)
    # wavLength would have to be pulled and is borko
    tol <- bind_rows(tol)
    timeDf <- distinct(select(tol, UTC, wavLength))
    timeDf$timeToNext <- 0
    timeDf$timeToNext[1:(nrow(timeDf)-1)] <- as.numeric(
        difftime(
            timeDf$UTC[2:nrow(timeDf)],
            timeDf$UTC[1:(nrow(timeDf)-1)],
            units='secs'
        )
    )
    timeDf$diffBetweenLength <- timeDf$timeToNext - timeDf$wavLength
    timeDf$diffBetweenLength[nrow(timeDf)] <- 0
    timeDf$wavLength <- NULL
    tol <- left_join(tol,
                     timeDf,
                     by='UTC'
    )
    if(plot) {
        tolPlot <- plotQAQCTol(tol)
        print(tolPlot)
    }
    tol
}

readHarpTf <- function(x) {
    if(!grepl('tf$', x)) {
        stop('Not a HARP transfer function .tf file')
    }
    tf <- read.fwf(x, widths=c(6, -3, 6))
    colnames(tf) <- c('frequency', 'gain')
    tf
}

checkCalibration <- function(x) {
    if(is.null(x) || is.na(x)) {
        return(NULL)
    }
    if(is.character(x)) {
        if(!file.exists(x)) {
            stop('Calibration file ', x, ' does not exist')
        }
        if(grepl('tf$', x)) {
            x <- readHarpTf(x)
            return(x)
        }
        if(grepl('csv$', x)) {
            x <- read.csv(x, stringsAsFactors = FALSE)
        }
        if(grepl('nc$', x)) {
            x <- readNcTf(x)
            return(x)
        }
    }
    if(!is.data.frame(x)) {
        stop('Calibration must be a dataframe, .tf, or .csv file')
    }
    calMapper <- data.frame(old=c('freq', 'f', 'gain db', 'gain.db'),
                            new=c('frequency', 'frequency', 'gain', 'gain'))
    names(x) <- tolower(names(x))
    for(i in 1:nrow(calMapper)) {
        if(!calMapper$old[i] %in% names(x)) {
            next
        }
        names(x)[names(x) == calMapper$old[i]] <- calMapper$new[i]
    }
    if(!all(c('frequency', 'gain') %in% names(x))) {
        stop('Could not parse "frequency" and "gain" columns from input')
    }
    x
}

readNcTf <- function(x) {
    if(!grepl('nc$', x)) {
        stop('Not a NetCDF calibration file')
    }
    nc <- nc_open(x)
    on.exit(nc_close(nc))
    gainVar <- c('gain', 'sensitivity') %in% names(nc$var)
    if(!'frequency' %in% names(nc$dim) ||
       !any(gainVar)) {
        stop('Could not find variable "sensitivity" and dim "frequency" in .nc file')
    }
    gainCol <- c('gain', 'sensitivity')[gainVar][1]
    freq <- nc$dim$frequency$vals
    ## may need to adjust HMD kine
    # we double round the name to avoid mismatched round-to-even behavior
    # labels <- nc$dim$frequency$val
    # labels[labels < 1e3] <- round(labels[labels < 1e3], 0)
    # labels[labels >= 1e3] <- round(labels[labels >= 1e3], 0)
    # labels <- paste0(freqType, '_', labels)
    ##
    sens <- ncvar_get(nc, gainCol)
    data.frame(frequency=freq, gain=sens)
}

plotQAQCTol <- function(x,
                        levels=c('ol', 'tol'), 
                        tBuffer=0,
                        dbRange=NULL,
                        freqMin=NULL,
                        channel=NULL,
                        title=NULL) {
    x <- PAMscapes:::toLong(x)
    if(!is.null(freqMin)) {
        x <- x[x$frequency >= freqMin, ]
    }
    levels <- match.arg(levels)
    plotLevels <- PAMscapes:::getOctaveLevels(levels, freqRange=range(x$frequency))
    x <- x[x$frequency %in% plotLevels$freqs, ]
    x <- x[!is.na(x$value), ]
    x$frequency <- factor(x$frequency)
    tRange <- range(x$UTC) + c(-1, 1) * tBuffer
    if(is.null(dbRange)) {
        dbRange <- range(x$value)
    }
    brks <- seq(from=floor(dbRange[1]/10)*10,
                to=ceiling(dbRange[2]/10)*10,
                by=10)
    if(!is.null(channel) &&
       'channel' %in% names(x)) {
        # x <- dplyr::filter(x, .data$channel %in% channel)
        x <- x[x$channel %in% channel, ]
    }
    g <- ggplot(x, aes(x=UTC, y=value, color=frequency)) +
        geom_line(linewidth=0.5) +
        scale_x_datetime(limits=tRange) +
        scale_y_continuous(limits=dbRange, breaks=brks)
    if('channel' %in% names(x) &&
       length(unique(x$channel)) > 1) {
        g <- g +
            facet_wrap(~.data$channel, ncol=1)
    }
    if(!is.null(title)) {
        g <- g + ggtitle(title)
    }
    g
}

plotQAQCGap <- function(x, title=NULL) {
    x <- distinct(x[c('UTC', 'file', 'diffBetweenLength', 'timeToNext')])
    names(x)[3:4] <- c('Wav End to Next File (s)',
                       'Time Between File Start (s)')
    x <- tidyr::pivot_longer(x, cols=c('Wav End to Next File (s)',
                                       'Time Between File Start (s)'))
    # units opts?
    g <- ggplot(x, aes(x=UTC, y=.data$value)) +
        geom_line() +
        facet_wrap(~name, scales='free', ncol=1) +
        theme(strip.text.x = element_text(size=12)) +
        ylab('Seconds')
    if(!is.null(title)) {
        g <- g + ggtitle(title)
    }
    g
}

plotQAQCTV <- function(x, title=NULL) {
    if(all(is.na(x$extBatt)) ||
       max(x$extBatt, na.rm=TRUE) == 0) {
        battCol1 <- 'intBatt'
        battCol2 <- NULL
    } else {
        # if first is all same value then plot will borko, so check
        if(diff(range(x[['extBatt']], na.rm=TRUE)) == 0) {
            battCol1 <- 'intBatt'
            battCol2 <- 'extBatt'
        } else {
            battCol1 <- 'extBatt'
            battCol2 <- 'intBatt'
        }
    }
    x <- distinct(select(x, any_of(c('UTC', 'temp', battCol1, battCol2))))
    x <- rename(x, 'Temperature (C)'='temp')
    colOrder <- c(battCol1, 'Temperature (C)', battCol2)
    g <- plotScaledTimeseries(x, columns=c(battCol1, 'Temperature (C)', battCol2), color=c('darkblue', 'darkorange', 'blue'))
    g <- g + ylab('Battery (V)')
    if(!is.null(title)) {
        g <- g + ggtitle(title)
    }
    g
}

wavToTime <- function(x) {
    if(length(x) > 1) {
        result <- lapply(x, wavToTime)
        result <- as.POSIXct(unlist(result), origin='1970-01-01 00:00:00', tz='UTC')
        return(result)
    }
    x <- basename(x)
    # fixes for clipping file structure
    x <- gsub('_Pre-Deployment', '', x)
    x <- gsub('_Post-Deployment', '', x)
    x <- gsub('_Pre-Retrieval', '', x)
    x <- gsub('_Post-Retrieval', '', x)
    x <- gsub('_CH1', '', x)
    format <- c('pamguard', 'pampal', 'soundtrap', 'sm3', 'icListens1', 'icListens2', 'AMAR')
    for(f in format) {
        switch(
            f,
            'pamguard' = {
                date <- gsub('.*([0-9]{8}_[0-9]{6}_[0-9]{3})\\.wav$', '\\1', x)
                posix <- as.POSIXct(substr(date, 1, 15), tz = 'UTC', format = '%Y%m%d_%H%M%S')
                if(is.na(posix)) next
                millis <- as.numeric(substr(date, 17, 19)) / 1e3
                if(!is.na(posix)) {
                    break
                }
            },
            'pampal' = {
                date <- gsub('.*([0-9]{14}_[0-9]{3})\\.wav$', '\\1', x)
                posix <- as.POSIXct(substr(date, 1, 14), tz = 'UTC', format = '%Y%m%d%H%M%S')
                if(is.na(posix)) next
                millis <- as.numeric(substr(date, 16, 18)) / 1e3
                if(!is.na(posix)) {
                    break
                }
            },
            'soundtrap' = {
                date <- gsub('.*\\.([0-9]{12})\\.wav$', '\\1', x)
                posix <- as.POSIXct(date, format = '%y%m%d%H%M%S', tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'sm3' = {
                date <- gsub('.*\\_([0-9]{8}_[0-9]{6})Z?\\.wav$', '\\1', x)
                posix <- as.POSIXct(date, format = '%Y%m%d_%H%M%S', tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'icListens1' = {
                date <- gsub('.*_([0-9]{8}-[0-9]{6})\\.wav$', '\\1', x)
                posix <- as.POSIXct(date, format = '%Y%m%d-%H%M%S', tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'icListens2' = {
                date <- gsub('.*_([0-9]{6}-[0-9]{6})\\.wav$', '\\1', x)
                posix <- as.POSIXct(date, format = '%y%m%d-%H%M%S', tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'AMAR' = {
                #'AMAR668.9.20210823T231318Z.wav' example
                date <- gsub('.*([0-9]{8}T[0-9]{6}Z)\\.wav$', '\\1', x)
                posix <- as.POSIXct(date, format='%Y%m%dT%H%M%SZ', tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            }
        )
    }
    posix + millis
}

processSoundtrapLogs <- function(dir, voltSelect=c('internal', 'external')) {
    if(is.character(dir)) {
        if(length(dir) == 1 && dir.exists(dir)) {
            dir <- list.files(dir, pattern='xml$', full.names=TRUE)
        }
        if(length(dir) > 1) {
            return(
                bind_rows(lapply(dir, processSoundtrapLogs, voltSelect=voltSelect))
            )
        }
        tryXml <- try(read_xml(dir))
        if(inherits(tryXml, 'try-error')) {
            warning('Unable to read file ', dir)
            return(NULL)
        }
        xml <- tryXml
    }
    if(!inherits(xml, 'xml_document')) {
        return(NULL)
    }
    result <- list()
    
    # try for auto-select based on HARDWARE_ID
    hardwareNode <- xml_find_all(xml, '//HARDWARE_ID')
    if(length(hardwareNode) == 0) {
        warning('File ', dir, ' does not appear to be a full XML log file')
        return(NULL)
    }
    result$model <- as.character(gsub(' ', '', xml_contents(hardwareNode)))
    # decide based on model if appropriate
    if(length(voltSelect) > 1) {
        voltSelect <- modelToVoltSelect(result$model)
    }
    voltNode <- switch(match.arg(voltSelect),
                       'internal' = '//INT_BATT',
                       'external' = '//EX_BATT'
    )
    startNode <- xml_find_all(xml, '//@SamplingStartTimeUTC')
    if(length(startNode) > 0) {
        result$startUTC <- stToPosix(as.character(xml_contents(startNode)))
    } else {
        result$startUTC <- NA
    }
    endNode <- xml_find_all(xml, '//@SamplingStopTimeUTC')
    if(length(endNode) > 0) {
        result$endUTC <- stToPosix(as.character(xml_contents(endNode)))
    } else {
        result$endUTC <- NA
    }
    # voltSelect internal or external, change to //INT_BATT
    battNode <- xml_find_all(xml, voltNode)
    if(length(battNode) > 0) {
        result$batt <- as.numeric(gsub(' ', '', as.character(xml_contents(battNode)))) * .001
    } else {
        result$batt <- NA
    }
    # voltSelect internal or external, change to //INT_BATT
    intBattNode <- xml_find_all(xml, '//INT_BATT')
    if(length(intBattNode) > 0) {
        result$intBatt <- as.numeric(gsub(' ', '', as.character(xml_contents(intBattNode)))) * .001
    } else {
        result$intBatt <- NA
    }
    # voltSelect internal or external, change to //INT_BATT
    extBattNode <- xml_find_all(xml, '//EX_BATT')
    if(length(extBattNode) > 0) {
        result$extBatt <- as.numeric(gsub(' ', '', as.character(xml_contents(extBattNode)))) * .001
    } else {
        result$extBatt <- NA
    }
    tempNode <- xml_find_all(xml, '//TEMPERATURE')
    if(length(tempNode) > 0) {
        result$temp <- as.numeric(gsub(' ', '', as.character(xml_contents(tempNode)))) * .01
    } else {
        result$temp <- NA
    }
    gapNode <- xml_find_all(xml, '//@CumulativeSamplingGap')
    if(length(gapNode) > 0) {
        result$gap <- as.numeric(gsub('\\s*us$', '', as.character(xml_contents(gapNode))))
    } else {
        result$gap <- NA
    }
    periodNode <- xml_find_all(xml, '//@SamplingTimePeriod')
    if(length(periodNode) > 0) {
        result$period <- as.numeric(gsub('\\s*us$', '', as.character(xml_contents(periodNode))))
    } else {
        result$period <- NA
    }
    sampleNode <- xml_find_all(xml, '//@SampleCount')
    if(length(sampleNode) > 0) {
        result$sampleCount <- as.numeric(as.character(xml_contents(sampleNode)))
    } else {
        result$sampleCount <- NA
    }
    result$fileName <- basename(dir)
    result$fileTime <- stFileToPosix(dir)
    result
}

modelToVoltSelect <- function(x) {
    if(x %in% c('ST4300')) {
        
    }
    if(x %in% c('ST640')) {
        
    }
    'internal'
}

stToPosix <- function(x) {
    parse_date_time(x, orders=c('%Y-%m-%dT%H:%M:%S', '%m/%d/%Y %I:%M:%S %p'), tz='UTC', exact=TRUE)
}

stFileToPosix <- function(x) {
    x <- basename(x)
    format <- '%y%m%d%H%M%S'
    as.POSIXct(gsub('(.*\\.)([0-9]{12})\\..*$', '\\2', x), format=format, tz='UTC')
}

# levels controls how far down we can go
mapProjectDir <- function(project, dir, levels=4, maxSubs=2000, verbose=TRUE) {
    if(is.null(project) || length(project) == 0) {
        character(0)
    }
    projMatch <- rep(NA, length(project))
    curDir <- dir
    subDirs <- dir
    while(levels > 0) {
        subBase <- basename(subDirs)
        thisMatch <- sapply(project, function(x) {
            any(x == subBase)
        })
        if(any(thisMatch)) {
            projMatch[thisMatch] <- sapply(project[thisMatch], function(x) {
                match <- subDirs[subBase == x]
                if(length(match) > 1) {
                    warning('Project ', x, ' matched multiple folders')
                    match <- NA
                }
                match
            })
        }
        # are we done? yay!
        toDo <- is.na(projMatch)
        if(!any(toDo)) {
            break
        }
        # if not, try to be smart about which subdirs to search next
        partialMatch <- sapply(project[toDo], function(x) {
            # parks aus does not follow same naming strucutre in
            # proj names and subfoldering
            if(grepl('PARKSAUSTRALIA', x) &&
               'PARKS_AUSTRALIA' %in% subBase) {
                return('PARKS_AUSTRALIA')
            }
            # check e.g. grepl(NEFSC_GOM, NEFSC_GOM_202412)
            hasSub <- sapply(subBase, function(y) grepl(y, x))
            if(any(hasSub)) {
                return(subBase[hasSub][1])
            }
            # ost organized by NRS09
            isOst <- grepl('^NRS[0-9]+$', subBase)
            if(any(isOst) &&
               grepl('_NRS[0-9]+$', x)) {
                matchNrs <- grepl(subBase, x)
                if(any(matchNrs)) {
                    return(subBase[matchNrs])
                }
            }
            NA
        })
        # if we found partials for all we can subset
        # otherwise gotta subdir all
        if(!anyNA(partialMatch)) {
            curDir <- subDirs[subBase %in% partialMatch]
        } else {
            curDir <- subDirs
        }
        # QAQC side of parks is org'd differently, not just within
        # the base folder, within base/rec perf
        isParksAus <- subBase == 'PARKS_AUSTRALIA'
        if(any(isParksAus) &&
           all(dir.exists(file.path(curDir[isParksAus], 'Recorder Performance')))) {
            # grepl('PROJECT_ADMIN_ACCDATA', curDir[isParksAus])) {
            curDir[isParksAus] <- paste0(curDir[isParksAus], '/Recorder Performance')
        }
        levels <- levels - 1
        if(length(curDir) > maxSubs) {
            if(verbose) {
                cat('Did not find matching folder, number of sub-directories',
                    ' exceeded maxSubs=', maxSubs, '.\n', sep='')
            }
            break
        }
        if(levels == 0 || length(curDir) == 0) {
            if(verbose) {
                cat('Did not find matching folder.\n')
            }
            break
        }
        if(verbose) {
            cat('Listing subfolders for ', length(curDir), ' folders...\n')
        }
        subDirs <- unlist(lapply(curDir, function(x) list.dirs(x, recursive=FALSE, full.names=TRUE)))
    }
    projMatch <- gsub(dir, '', projMatch)
    projMatch <- gsub('^/', '', projMatch)
    projMatch
}

parseDeviceId <- function(x) {
    x <- tolower(x)
    if(!grepl('soundtrap', x)) {
        return(NA)
    }
    x <- gsub(' ', '', x)
    x <- strsplit(x, '-')[[1]]
    if(length(x) != 2) {
        return(NA)
    }
    x <- x[2]
    x <- gsub('\\(copy\\)', '', x)
    x
}

addNefscDirs <- function(log, 
                         recBase=NULL, 
                         qaqcBase=NULL,
                         tempBase=NULL, 
                         teleBase=NULL, 
                         levels=6, 
                         verbose=TRUE) {
    # only try to add dirs if they are missing or if base is same
    # e.g. don't try if new BOTTOM_MOUNTED but old was not
    # fix bad windows slash
    dirCols <- c('projectBaseDir', 'projectDir', 
                 'qaqcBaseDir', 'qaqcDir', 
                 'tempBaseDir', 'tempDir',
                 'teleBaseDir', 'teleDir')
    for(d in dirCols) {
        log[[d]] <- gsub('\\\\', '/', log[[d]])
    }
    if(is.null(log) || nrow(log) == 0) {
        warning('Log data is empty! Check project name spelling if you tried to subset.')
        return(log)
    }
    
    # check which projects are supposed to have data
    hasData <- log$qaqcStatus != 'NoData'
    # check which do not yet have existing directory
    for(r in recBase) {
        if(!dir.exists(r)) {
            warning('Recording base folder "', r, '" does not exist', 
                    call.=FALSE)
            recBase <- recBase[recBase != r]
            next
        }
        noProjLog <- sapply(file.path(log$projectBaseDir, log$projectDir), function(x) is.na(x) || !dir.exists(x))
        projCheck <- hasData & noProjLog
        if(!any(projCheck)) {
            break
        }
        cat('Searching for recording folders\n')
        projDirs <- mapProjectDir(log$projectName[projCheck], 
                                  dir=r, 
                                  levels=levels,
                                  verbose=verbose)
        log$projectDir[projCheck] <- projDirs
        log$projectBaseDir[projCheck][!is.na(projDirs)] <- r
    }
    
    for(q in qaqcBase) {
        if(!dir.exists(q)) {
            warning('QAQC base folder "', q, '" does not exist', 
                    call.=FALSE)
            qaqcBase <- qaqcBase[qaqcBase != q]
            next
        }
        noQaqcLog <- sapply(file.path(log$qaqcBaseDir, log$qaqcDir), function(x) is.na(x) || !dir.exists(x))
        qaqcCheck <- hasData & noQaqcLog
        if(!any(qaqcCheck)) {
            break
        }
        cat('Searching for QAQC output folders\n')
        qaqcDirs <- mapProjectDir(log$projectName[qaqcCheck], 
                                  dir=q, 
                                  levels=levels+1, 
                                  verbose=verbose)
        log$qaqcDir[qaqcCheck] <- qaqcDirs
        log$qaqcBaseDir[qaqcCheck][!is.na(qaqcDirs)] <- q
    }
    
    for(t in tempBase) {
        if(!dir.exists(t)) {
            warning('Temperature base folder "', t, '" does not exist', 
                    call.=FALSE)
            tempBase <- tempBase[tempBase != t]
            next
        }
        noTempLog <- sapply(file.path(log$tempBaseDir, log$tempDir), function(x) is.na(x) || !dir.exists(x))
        isSoundtrap <- grepl('soundtrap', tolower(log$deviceName))
        tempCheck <- hasData & noTempLog & isSoundtrap
        if(!any(tempCheck)) {
            break
        }
        cat('Searching for temperature log output folders\n')
        tempDirs <- mapProjectDir(log$projectName[tempCheck],
                                  dir=t,
                                  levels=levels, 
                                  verbose=verbose)
        log$tempDir[tempCheck] <- tempDirs
        log$tempBaseDir[tempCheck][!is.na(tempDirs)] <- t
    }
    
    for(t in teleBase) {
        if(!dir.exists(t)) {
            warning('Telemetry base folder "', t, '" does not exist', 
                    call.=FALSE)
            teleBase <- teleBase[teleBase != t]
            next
        }
        noTeleLog <- sapply(file.path(log$teleBaseDir, log$teleDir), function(x) is.na(x) || !dir.exists(x))
        teleCheck <- hasData & noTeleLog
        if(!any(teleCheck)) {
            break
        }
        cat('Searching for telemetry output folders\n')
        teleDirs <- mapProjectDir(log$projectName[teleCheck],
                                  dir=t,
                                  levels=levels, 
                                  verbose=verbose)
        log$teleDir[teleCheck] <- teleDirs
        log$teleBaseDir[teleCheck][!is.na(teleDirs)] <- t
    }
    
    # check for missing
    if(length(recBase) > 0) {
        projBad <- is.na(log$projectDir[projCheck])
        if(any(projBad)) {
            warning('Could not find wav folders for ',
                    sum(projBad), 
                    ' projects:\n', 
                    paste0(log$projectName[projCheck][projBad], collapse=', '))
        }
    }
    if(length(qaqcBase) > 0) {
        qaqcBad <- is.na(log$qaqcDir[qaqcCheck])
        if(any(qaqcBad)) {
            warning('Could not find QAQC folders for ',
                    sum(qaqcBad), 
                    ' projects:\n', 
                    paste0(log$projectName[qaqcCheck][qaqcBad], collapse=', '),
                    '\nThese must be created manually.')
        }
    }
    if(length(tempBase) > 0) {
        tempBad <- is.na(log$tempDir[tempCheck])
        if(any(tempBad)) {
            warning('Could not find temperature folders for ',
                    sum(tempBad),
                    ' projects:\n',
                    paste0(log$projectName[tempCheck][tempBad], collapse=', '),
                    '\nThese must be created manually.')
        }
    }
    if(length(teleBase) > 0) {
        teleBad <- is.na(log$teleDir[teleCheck])
        if(any(teleBad)) {
            warning('Could not find telemetry folders for ',
                    sum(teleBad),
                    ' projects:\n',
                    paste0(log$projectName[teleCheck][teleBad], collapse=', '),
                    '\nThese must be created manually.')
        }
    }
    # checking for calibration files
    calChecked <- 0
    calFound <- 0
    for(i in 1:nrow(log)) {
        if(!dir.exists(file.path(log$qaqcBaseDir[i], log$qaqcDir[i]))) {
            next
        }
        if(!is.na(log$calibration[i]) &&
           file.exists(log$calibration[i])) {
            next
        }
        # dont check for calibration unless we might run it
        if(!log$qaqcStatus[i] %in% c('NoQAQC', 'TimeChecked', 'ClipOnly')) {
            next
        }
        log$calibration[i] <- findCalibration(file.path(log$qaqcBaseDir[i], log$qaqcDir[i]), log$calibration[i])
        calChecked <- calChecked + 1
        calFound <- calFound + !is.na(log$calibration[i])
    }
    cat('Found', calFound, 'calibration files in', calChecked, 'project folders\n')
    log
}

readPaUpload <- function(x) {
    if(!file.exists(x)) {
        stop('PA Data Upload file does not exist')
    }
    if(grepl('csv$', x)) {
        status <- read.csv(x, skip=4, stringsAsFactors = FALSE, na.strings=c('NA', ''))
    } else if(grepl('xlsx{0,1}$', x)) {
        sheetList <- readxl::excel_sheets(x)
        if('PA Data - SoundTrap, HARU, HARP' %in% sheetList) {
            return(readPaUploadSmartsheets(x))
        }
        status <- data.frame(readxl::read_excel(x, skip=4))
        # status[[1]][is.na(status[[1]])] <- ''
    }
    
    statHeaders <- seq(from=1, to=nrow(status), by=8)
    statHeaders <- statHeaders[!is.na(status[[1]][statHeaders])]
    status <- split(status[1:(tail(statHeaders, 1)+7), ], rep(statHeaders, each=8))
    status <- bind_rows(
        lapply(
            status, function(x) {
                proj <- list(
                    projectName = x[1, 3],
                    deviceName = x[1, 1],
                    deploymentMakara = x[3, 4],
                    recoveryMakara = x[4, 4],
                    tempUpload = x[5, 4],
                    dataExtracted = x[6, 4],
                    TOLComplete = x[7, 4],
                    useableMakara = x[8, 4]
                )
                proj$deviceId <- parseDeviceId(proj$deviceName)
                proj
            }
        )
    )
}

readPaUploadSmartsheets <- function(x) {
    status <- read_excel(x, sheet = 1)
    status <- status[status$Status != 'Done', ]
    status <- list(
        projectName = status[['Project Name']],
        deviceName = status[['Item']],
        deploymentMakara = status[['Status: Deployment data entered into Makara']],
        recoveryMakara = status[['Status: Recovery data entered into Makara']],
        tempUpload = status[['Status: Temperature logger data uploaded']],
        dataExtracted = status[['Status: Data files extracted on Stellwagen server']],
        TOLComplete = status[['Status: (QAQC #1) TOL completed']],
        useableMakara = status[['Status: (QAQC #2) Usable dates entered in Makara']],
        usableStartTime = status[['Usable Data Timeline - Start Time']],
        usableEndTime = status[['Usable Data Timeline - End Time']],
        usableStartDate = status[['Usable Data Timeline - Start Date']],
        usableEndDate = status[['Usable Data Timeline - End Date']]
    )
    hasTime <- !is.na(status$usableStartTime) &
        !is.na(status$usableEndTime) &
        !is.na(status$usableStartDate) &
        !is.na(status$usableEndDate)
    status$usableStart <- NA
    status$usableEnd <- NA
    status$usableStart[hasTime] <- paste0(status$usableStartDate[hasTime],
                                          'T',
                                          status$usableStartTime[hasTime],
                                          'Z')
    status$usableEnd[hasTime] <- paste0(status$usableEndDate[hasTime],
                                        'T',
                                        status$usableEndTime[hasTime],
                                        'Z')
    # status$usableEndTime <- NULL
    # status$usableEndDate <- NULL
    # status$usableStartTime <- NULL
    # status$usableStartDate <- NULL
    status$deviceId <- sapply(status$deviceName, parseDeviceId)
    for(c in c('deploymentMakara', 'recoveryMakara')) {
        # do I need to change certian text to NA? i dont think so
    }
    data.frame(status)
}

readRecPerf <- function(x) {
    if(!file.exists(x)) {
        stop('Recorder Performance file does not exist')
    }
    if(grepl('Instrument Tracking', x)) {
        recorder <- data.frame(readxl::read_excel(x, sheet=1))
        recorder <- recorder[c('Item.ID', 'Sensitivity')]
        names(recorder) <- c('deviceId', 'sensitivity')
        recorder <- recorder[!is.na(recorder$sensitivity), ]
        recorder$deviceId <- as.character(round(as.numeric(recorder$deviceId), 0))
        # recorder <- distinct(recorder)
    } else if(grepl('csv$', x)) {
        recorder <- read.csv(x, skip=4, stringsAsFactors = FALSE, na.strings=c('NA', ''))
        recorder <- recorder[c('Serial.Number', 'Sensitivity')]
    } else if(grepl('xlsx{0,1}$', x)) {
        recorder <- data.frame(readxl::read_excel(x, skip=4, .name_repair = 'minimal'))
        recorder <- recorder[c('Serial.Number', 'Sensitivity')]
    }
    names(recorder) <- c('deviceId', 'sensitivity')
    recorder$deviceId <- as.character(recorder$deviceId)
    recorder$sensitivity <- as.numeric(recorder$sensitivity)
    recorder$sensitivity <- recorder$sensitivity * -1
    distinct(recorder)
}

readDataQaqc <- function(x) {
    if(!file.exists(x)) {
        stop('QAQC Data spreadsheet does not exist')
    }
    sheets <- readxl::excel_sheets(x)
    result <- vector('list', length=length(sheets))
    names(result) <- sheets
    for(s in sheets) {
        thisSheet <- readxl::read_excel(x, sheet=s, skip=5, .name_repair = 'minimal', col_types='list')
        startCol <- grep('USABLE_START', names(thisSheet), value=TRUE)
        endCol <- grep('USABLE_END', names(thisSheet), value=TRUE)
        projCol <- grep('PROJECT NAME', names(thisSheet), value=TRUE)
        if(length(startCol) == 0 ||
           length(endCol) == 0 ||
           length(projCol) == 0) {
            next
        }
        thisSheet <- thisSheet[c(projCol, startCol, endCol)]
        # thisSheet[[2]] <- as.character(thisSheet[[2]])
        # thisSheet[[3]] <- as.character(thisSheet[[3]])
        names(thisSheet) <- c('projectName', 'usableStart', 'usableEnd')
        thisSheet[['projectName']] <- unlist(thisSheet[['projectName']])
        for(col in c('usableStart', 'usableEnd')) {
            timeVals <- unlist(thisSheet[[col]])
            for(i in seq_along(thisSheet[[col]])) {
                if(inherits(thisSheet[[col]][[i]], 'POSIXct')) {
                    timeVals[i] <- psxTo8601(thisSheet[[col]][[i]])
                }
            }
            thisSheet[[col]] <- timeVals
        }
        result[[s]] <- thisSheet
    }
    result <- bind_rows(result)
    result
}

nefscMondayToLog <- function(dataUpload, recPerf=NULL, qaqcSheet=NULL) {
    status <- readPaUpload(dataUpload)
    if(!is.null(recPerf)) {
        recorder <- readRecPerf(recPerf)
        status <- left_join(status, recorder, by='deviceId')
        noSens <- is.na(status$sensitivity)
        if(any(noSens)) {
            warning('\nCould not find matching sensitivity values for ', sum(noSens),
                    ' recording devices:\n', 
                    paste0(status$deviceName[noSens], collapse=', '))
        }
    } else {
        status$sensitivity <- NA
        warning('No recorder information provided, all sensitivity values are NA')
    }
    if(!is.null(qaqcSheet)) {
        qSheet <- readDataQaqc(qaqcSheet)
        status <- left_join(status, qSheet, by='projectName')
    } else if(!all(c('usableStart', 'usableEnd') %in% names(status))) {
        status$usableStart <- NA
        status$usableEnd <- NA
    }
    noData <- tolower(status$dataExtracted) %in% c(NA, 'not applicable')
    noData[!is.na(status$usableStart) & !is.na(status$usableEnd)] <- FALSE
    noStart <- !noData & is.na(status$usableStart)
    noEnd <- !noData & is.na(status$usableEnd)
    if(any(noStart | noEnd)) {
        noClipProj <- unique(status$projectName[noStart | noEnd])
        warning(sum(noStart), ' Start and ',
                sum(noEnd), ' End times were missing for project(s):\n',
                paste0(noClipProj, collapse=', '))
    }
    # if its not NA and we cant parse it, need to fix
    badStart <- !is.na(status$usableStart) & is.na(parseQDate(status$usableStart))
    badEnd <- !is.na(status$usableEnd) & is.na(parseQDate(status$usableEnd))
    
    if(any(badStart | badEnd)) {
        warning(sum(badStart), ' Start and ',
                sum(badEnd), ' End times could not be automatically',
                ' parsed to datetimes, they must be manually changed to',
                ' YYYY-MM-DDTHH:MM:SSZ format')
    }
    notRun <- !noData & is.na(status$TOLComplete)
    isRun <- !notRun & status$TOLComplete == 'Done'
    status$qaqcStatus <- 'NoData'
    status$qaqcStatus[noData] <- 'NoData'
    status$qaqcStatus[notRun] <- 'NoQAQC'
    status$qaqcStatus[isRun] <- 'QAQCRun'
    
    log <- data.frame(
        projectBaseDir = NA,
        projectDir = NA,
        projectName = status$projectName,
        deviceName = status$deviceName,
        deviceId = status$deviceId,
        sensitivity = status$sensitivity,
        calibration = NA,
        usableStart = status$usableStart,
        usableEnd = status$usableEnd,
        qaqcStatus = status$qaqcStatus,
        qaqcBaseDir = NA,
        qaqcDir = NA
    )
    log
}

nefscSmartToLog <- function(secrets, loadAll=FALSE) {
    status <- readPaDataSmart(secrets, loadAll=loadAll)
    recorder <- readInsTrackSmart(secrets)
    dep <- readStDeploymentSmart(smartsheetSecrets) %>% 
        select(projectName = Name,
               deviceId = 'ST600 Serial Number:',
               multiChannel = 'Is SoundTrap single channel or multi-channel?',
               channel1 = 'Channel 1: Hydrophone Serial Number',
               channel2 = 'Channel 2: Hydrophone Serial Number',
               hydroSN = 'Hydrophone Receiver SN')
    status <- left_join(status, dep, by=c('projectName', 'deviceId'),
                        relationship='one-to-one')
    status <- left_join(status, recorder, by='deviceId') %>% 
        left_join(rename(recorder, ch1sens=sensitivity), by=c('channel1'='deviceId')) %>% 
        left_join(rename(recorder, ch2sens=sensitivity), by=c('channel2'='deviceId')) %>% 
        left_join(rename(recorder, hydroSN=deviceId, hydroSens=sensitivity), by='hydroSN')
    # status <- left_join(status, recorder, by='deviceId')
    noSens <- is.na(status$sensitivity)
    if(any(noSens)) {
        warning('\nCould not find matching sensitivity values for ', sum(noSens),
                ' recording devices:\n', 
                paste0(status$deviceName[noSens], collapse=', '),
                ' from deployments ', printN(status$projectName[noSens]))
    }
    addSens <- !is.na(status$hydroSens)
    if(any(addSens)) {
        sens <- -1*abs(as.numeric(status$sensitivity[i])) - abs(status$ch2sens[i])
        status$sensitivity[addSens] <- status$sensitivity[addSens] + status$hydroSens[addSens]
    }
    isMulti <- !is.na(status$multiChannel) & status$multiChannel == 'Multiple Channels'
    miss1 <- is.na(status$ch1sens[isMulti])
    miss2 <- is.na(status$ch2sens[isMulti])
    if(any(miss1 | miss2)) {
        missHys <- unique(c(status$channel1[isMulti][miss1],
                            status$channel2[isMulti][miss2]))
        missDeps <- unique(c(status$projectName[isMulti][miss1],
                             status$projectName[isMulti][miss2]))
        warning('Could not find sensitivity for hydrophone(s) ', printN(missHys, Inf),
                ' from deployment(s) ', printN(missDeps, Inf))
    }
    status$sensitivity <- as.character(status$sensitivity)
    status$calibration <- as.character(status$calibration)
    for(i in which(isMulti)) {
        if(any(miss1 | miss2) &&
           status$projectName[i] %in% missDeps) {
            next
        }
        sens <- -1*abs(as.numeric(status$sensitivity[i])) - abs(c(status$ch1sens[i], status$ch2sens[i]))
        status$sensitivity[i] <- paste0(sens, collapse=',')
    }
    noData <- tolower(status$dataExtracted) %in% c(NA, 'not applicable')
    noData[!is.na(status$usableStart) & !is.na(status$usableEnd)] <- FALSE
    noStart <- !noData & is.na(status$usableStart)
    noEnd <- !noData & is.na(status$usableEnd)
    if(any(noStart | noEnd)) {
        noClipProj <- unique(status$projectName[noStart | noEnd])
        warning(sum(noStart), ' Start and ',
                sum(noEnd), ' End times were missing for project(s):\n',
                paste0(noClipProj, collapse=', '))
    }
    # if its not NA and we cant parse it, need to fix
    badStart <- !is.na(status$usableStart) & is.na(parseQDate(status$usableStart))
    badEnd <- !is.na(status$usableEnd) & is.na(parseQDate(status$usableEnd))
    
    if(any(badStart | badEnd)) {
        warning(sum(badStart), ' Start and ',
                sum(badEnd), ' End times could not be automatically',
                ' parsed to datetimes, they must be manually changed to',
                ' YYYY-MM-DDTHH:MM:SSZ format')
    }
    notRun <- !noData & is.na(status$TOLComplete)
    isRun <- !notRun & status$TOLComplete == 'Done'
    status$qaqcStatus <- 'NoData'
    status$qaqcStatus[noData] <- 'NoData'
    status$qaqcStatus[notRun] <- 'NoQAQC'
    status$qaqcStatus[isRun] <- 'QAQCRun'
    
    log <- data.frame(
        projectBaseDir = NA,
        projectDir = NA,
        projectName = status$projectName,
        deviceName = status$deviceName,
        deviceId = status$deviceId,
        sensitivity = status$sensitivity,
        calibration = status$calibration,
        usableStart = status$usableStart,
        usableEnd = status$usableEnd,
        qaqcStatus = status$qaqcStatus,
        qaqcBaseDir = NA,
        qaqcDir = NA,
        tempBaseDir = NA,
        tempDir = NA,
        teleBaseDir = NA,
        teleDir = NA,
        deploymentDate = status$deploymentDate,
        recoveryDate = status$recoveryDate
    )
    log
}

readPaDataSmart <- function(secrets=NULL, token, id, loadAll=FALSE) {
    if(!is.null(secrets)) {
        secrets <- readSmartSecrets(secrets)
        token <- secrets$smart_key
        id <- secrets$pa_data_id
    }
    header <- add_headers(Authorization = paste0('Bearer ', token))
    base <- 'https://api.smartsheetgov.com/2.0/sheets'
    apiData <- GET(url=paste0(base, '/', id), config=header)
    status <- smartToDf(apiData)
    if(isFALSE(loadAll)) {
        status <- status[status$Status != 'Done', ]
    }
    status <- list(
        projectName = status[['Project Name']],
        deviceName = status[['Item']],
        deploymentMakara = status[['Status: Deployment data entered into Makara']],
        recoveryMakara = status[['Status: Recovery data entered into Makara']],
        tempUpload = status[['Status: Temperature data uploaded']],
        dataExtracted = status[['Status: Data files extracted on Stellwagen server']],
        TOLComplete = status[['Status: (QAQC #1) TOL completed']],
        useableMakara = status[['Status: (QAQC #2) Usable dates entered in Makara']],
        usableStartTime = status[['Usable Data Timeline - Start Time']],
        usableEndTime = status[['Usable Data Timeline - End Time']],
        usableStartDate = status[['Usable Data Timeline - Start Date']],
        usableEndDate = status[['Usable Data Timeline - End Date']],
        deploymentDate = status[['Deployment Timeline - Start']],
        recoveryDate = status[['Deployment Timeline - End']]
    )
    hasTime <- !is.na(status$usableStartTime) &
        !is.na(status$usableEndTime) &
        !is.na(status$usableStartDate) &
        !is.na(status$usableEndDate)
    status$usableStart <- NA
    status$usableEnd <- NA
    status$usableStart[hasTime] <- paste0(status$usableStartDate[hasTime],
                                          'T',
                                          status$usableStartTime[hasTime],
                                          'Z')
    status$usableEnd[hasTime] <- paste0(status$usableEndDate[hasTime],
                                        'T',
                                        status$usableEndTime[hasTime],
                                        'Z')
    status$deviceId <- sapply(status$deviceName, parseDeviceId)
    for(c in c('deploymentMakara', 'recoveryMakara')) {
        # do I need to change certian text to NA? i dont think so
    }
    data.frame(status)
}

readSmartSecrets <- function(x) {
    if(is.list(x) &&
       all(c('smart_key', 'pa_data_id', 'ins_track_id') %in% names(x))) {
        return(x)
    }
    text <- readLines(x)
    text <- strsplit(text, ':')
    text <- lapply(text, function(t) {
        base <- gsub("\\s|'", '', t)
        out <- list(base[2])
        names(out) <- base[1]
        out
    })
    text <- unlist(text, recursive=FALSE)
    text
}

readStDeploymentSmart <- function(secrets=NULL, token, id='8633482340525964') {
    if(!is.null(secrets)) {
        secrets <- readSmartSecrets(secrets)
        token <- secrets$smart_key
        # id <- secrets$st_deployment_id
    }
    header <- add_headers(Authorization = paste0('Bearer ', token))
    base <- 'https://api.smartsheetgov.com/2.0/sheets'
    apiData <- GET(url=paste0(base, '/', id), config=header)
    data <- smartToDf(apiData)
    # data <- data %>%
    #     filter(Status == 'Recovered')
    data[['ST600 Serial Number:']] <- gsub('\\*', '', data[['ST600 Serial Number:']])
    data
}

smartToDf <- function(x) {
    data <- fromJSON(rawToChar(x$content))
    cols <- sapply(data$columns, function(x) x$title)
    rows <- lapply(data$rows, function(r) {
        one <- lapply(r$cells, function(c) {
            val <-as.character(c$value)
            # bind_rows doenst like len 0 parts
            if(length(val) == 0) {
                return(NA)
            }
            val
        })
        names(one) <- cols
        one
    })
    result <- bind_rows(rows)
    result
}

readInsTrackSmart <- function(secrets=NULL, token, id) {
    if(!is.null(secrets)) {
        secrets <- readSmartSecrets(secrets)
        token <- secrets$smart_key
        id <- secrets$ins_track_id
    }
    header <- add_headers(Authorization = paste0('Bearer ', token))
    base <- 'https://api.smartsheetgov.com/2.0/sheets'
    apiData <- GET(url=paste0(base, '/', id), config=header)
    recorder <- smartToDf(apiData)
    recorder <- recorder[c('Item ID', 'Sensitivity')]
    names(recorder) <- c('deviceId', 'sensitivity')
    recorder <- recorder[!is.na(recorder$sensitivity), ]
    recorder$deviceId <- as.character(round(as.numeric(recorder$deviceId), 0))
    recorder$sensitivity <- as.numeric(recorder$sensitivity)
    recorder$sensitivity <- recorder$sensitivity * -1
    data.frame(distinct(recorder))
}

# this tries to parse dates from an excel sheet
parseQDate <- function(x) {
    if(length(x) > 1) {
        result <- lapply(x, parseQDate)
        result <- as.POSIXct(unlist(result), origin='1970-01-01 00:00:00', tz='UTC')
        return(result)
    }
    if(is.na(x)) {
        return(NA_POSIXct_)
    }
    if(x == '') {
        return(NA_POSIXct_)
    }
    x <- gsub('^\\s*', '', x)
    x <- gsub('\\s*$', '', x)
    if(x == '') {
        return(NA_POSIXct_)
    }
    tryNum <- suppressWarnings(as.numeric(x))
    if(!is.na(tryNum)) {
        # this is the excel numeric date - so dumb
        return(as.POSIXct((tryNum - 2)*3600*24, origin='1900-01-01', tz='UTC'))
    }
    result <- suppressWarnings(
        parse_date_time(x, orders=c('%Y-%m-%d %H:%M:%S', '%m/%d/%Y %H:%M:%S'), tz='UTC')
    )
    if(is.na(result)) {
        return(NA_POSIXct_)
    }
    result
}

# just trying converting any .tf or .csv files to a calibration
findCalibration <- function(dir, cal=NULL) {
    if(!is.null(cal)) {
        calNum <- suppressWarnings(as.numeric(cal))
        if(!is.na(calNum)) {
            return(cal)
        }
    }
    files <- list.files(dir, full.names=TRUE, recursive=FALSE)
    hasTf <- grepl('tf$', files)
    hasCsv <- grepl('csv$', files)
    hasNc <- grepl('nc$', files)
    possCal <- hasTf | hasCsv | hasNc
    if(!any(possCal)) {
        return(NA)
    }
    possFiles <- files[possCal]
    if(!is.null(cal) &&
       !is.na(cal) &&
       any(grepl(basename(cal), possFiles))) {
        possFiles <- possFiles[grepl(basename(cal), possFiles)]
    }
    for(f in possFiles) {
        tryCal <- try(checkCalibration(f), silent=TRUE)
        # if this is NULL or returned an error then it bad
        if(!is.null(tryCal) && !inherits(tryCal, 'try-error')) {
            return(f)
        }
    }
    NA
}

readIssueLog <- function(x) {
    if(dir.exists(x)) {
        files <- list.files(x, full.names=TRUE, recursive=FALSE)
        iLog <- grepl('QAQC_Issues\\.csv$', files)
        if(!any(iLog)) {
            warning('Could not find QAQC_Issues.csv in folder ', x)
            return(NULL)
        }
        x <- files[iLog][1]
    }
    if(!file.exists(x)) {
        stop('File ', x, ' does not exist')
    }
    data <- read.csv(x, stringsAsFactors = FALSE)
    issueCols <- c('UTC', 'file', 'value', 'projectName',
                   'source', 'comment', 'issueChecked', 'qaqcDate')
    if(!all(issueCols %in% names(data))) {
        warning(x, ' does not appear to be an issue log file')
        return(NULL)
    }
    data$UTC <- parse_date_time(data$UTC, orders=c('%Y-%m-%d %H:%M:%S', '%m/%d/%Y %H:%M:%S'), tz='UTC')
    data$qaqcDate <- parse_date_time(data$qaqcDate, orders=c('%Y-%m-%d %H:%M:%S', '%m/%d/%Y %H:%M:%S'), tz='UTC')
    data$value <- as.character(data$value)
    data
}

# FECK okay this is harder to keep track of
# what if we remove from existing we want to keep track
# of that
# but for all new we want to append all
saveIssueLog <- function(data, dir) {
    if(!dir.exists(dir)) {
        stop('Folder ', dir, ' does not exist')
    }
    outfile <- file.path(dir, 'QAQC_Issues.csv')
    canWrite <- isFileWritable(outfile)
    if(isFALSE(canWrite)) {
        warning('File ', outfile, ' appears to be open, cannot save issues')
        return(NULL)
    }
    old <- try(readIssueLog(dir), silent=TRUE)
    # if we didnt find any old data
    if(is.null(old) || inherits(old, 'try-error') || nrow(old) == 0) {
        data$UTC <- psxTo8601(data$UTC)
        data$qaqcDate <- psxTo8601(data$qaqcDate)
        write.csv(data, file=outfile, row.names=FALSE)
        return(invisible(outfile))
    }
    data <- bind_rows(old, data)
    data$UTC <- psxTo8601(data$UTC)
    data$qaqcDate <- psxTo8601(data$qaqcDate) 
    data <- distinct(data)
    write.csv(data, file=outfile, row.names=FALSE)
    invisible(outfile)
}

psxTo8601 <- function(x) {
    if(is.character(x)) {
        return(x)
    }
    format(x, format='%Y-%m-%dT%H:%M:%SZ')
}

readQLog <- function(x) {
    if(dir.exists(x)) {
        files <- list.files(x, full.names=TRUE, recursive=FALSE)
        qlog <- grepl('QAQC_Log\\.csv$', files)
        if(!any(qlog)) {
            stop('Could not find QAQC_Log.csv in folder ', x)
        }
        x <- files[qlog][1]
    }
    if(!file.exists(x)) {
        stop('File ', x, ' does not exist')
    }
    data <- read.csv(x, stringsAsFactors = FALSE)
    if(!isQaqcLog(data)) {
        stop(x, ' does not appear to be a QAQC log file')
    }
    dirCols <- c('projectBaseDir', 'projectDir', 
                 'qaqcBaseDir', 'qaqcDir', 
                 'tempBaseDir', 'tempDir',
                 'teleBaseDir', 'teleDir')
    for(d in dirCols) {
        if(!d %in% names(data)) {
            data[[d]] <- NA
        }
        data[[d]] <- gsub('\\\\', '/', data[[d]])
    }
    data$deviceId <- as.character(data$deviceId)
    data$sensitivity <- as.character(data$sensitivity)
    data$calibration <- as.character(data$calibration)
    data <- checkValidStatus(data)
    data
}

# update tells this how to handle projects that are in both the
# old and new log data
# "new"  means only fill in missing data from the old columns,
#        and only update the QAQC status to one further down
#        the processing chain
# "all"  means fully replace the old data with the new data
# "none" means don't change any old data
saveQLog <- function(data, dir, update=c('new', 'all', 'none')) {
    if(!dir.exists(dir)) {
        stop('Folder ', dir, ' does not exist')
    }
    old <- try(readQLog(dir), silent=TRUE)
    data$qaqcStatus <- checkValidStatus(data$qaqcStatus)
    # if we didnt find any old data
    outfile <- file.path(dir, 'QAQC_Log.csv')
    canWrite <- isFileWritable(outfile)
    if(isFALSE(canWrite)) {
        warning('File ', outfile, ' appears to be open, cannot save log')
        return(NULL)
    }
    data$usableStart <- psxTo8601(data$usableStart)
    data$usableEnd <- psxTo8601(data$usableEnd)
    if(is.null(old) || inherits(old, 'try-error') || nrow(old) == 0) {
        write.csv(data, file=outfile, row.names=FALSE)
        return(invisible(outfile))
    }
    old$qaqcStatus <- checkValidStatus(old$qaqcStatus)
    # make sure both are chars to combine later
    old$usableStart <- psxTo8601(old$usableStart)
    old$usableEnd <- psxTo8601(old$usableEnd)
    # setting up directory fixing
    oldP <- unique(old$projectBaseDir)
    oldP <- oldP[!is.na(oldP)]
    oldQ <- unique(old$qaqcBaseDir)
    oldQ <- oldQ[!is.na(oldQ)]
    newP <- unique(data$projectBaseDir)
    newP <- newP[!is.na(newP)]
    if(length(newP) > 0) {
        newP <- newP[dir.exists(newP)]
    }
    newQ <- unique(data$qaqcBaseDir)
    newQ <- newQ[!is.na(newQ)]
    if(length(newQ) > 0) {
        newQ <- newQ[dir.exists(newQ)]
    }
    old$PROJIX <- paste0(old$projectName, '-', old$deviceId)
    data$PROJIX <- paste0(data$projectName, '-', data$deviceId)
    switch(match.arg(update),
           'new' = {
               oldInNew <- old$PROJIX[old$PROJIX %in% data$PROJIX]
               # possible columns we want to update - others are directory folders
               # that get handled with addNefscDir
               updateCols <- c('deviceName', 'deviceId', 'sensitivity',
                               'calibration', 'usableStart', 'usableEnd',
                               'deploymentDate', 'recoveryDate')
               updateDirs <- c('qaqcDir', 'projectDir', 'tempDir', 'teleDir')
               # check if status is further along the line, others are NA
               projUpdated <- character(0)
               for(proj in oldInNew) {
                   oldIx <- which(old$PROJIX == proj)
                   newIx <- data$PROJIX == proj
                   for(c in updateCols) {
                       if(!c %in% names(old)) {
                           old[[c]] <- NA
                       }
                       if(is.na(old[[c]][oldIx]) &&
                          !is.na(data[[c]][newIx])) {
                           old[[c]][oldIx] <- data[[c]][newIx]
                           projUpdated <- c(projUpdated, proj)
                           # always update these with new values
                       } else if(c %in% c('usableStart', 'usableEnd') &&
                                 !is.na(data[[c]][newIx]) &&
                                 data[[c]][newIx] != old[[c]][oldIx]) {
                           old[[c]][oldIx] <- data[[c]][newIx]
                           projUpdated <- c(projUpdated, proj)
                       }
                   }
                   for(d in updateDirs) {
                       switch(
                           d,
                           'qaqcDir' =  {
                               oldDir <- file.path(old$qaqcBaseDir[oldIx], old$qaqcDir[oldIx])
                               newDir <- file.path(data$qaqcBaseDir[newIx], data$qaqcDir[newIx])
                           },
                           'projectDir' = {
                               oldDir <- file.path(old$projectBaseDir[oldIx], old$projectDir[oldIx])
                               newDir <- file.path(data$projectBaseDir[newIx], data$projectDir[newIx])
                           },
                           'tempDir' = {
                               oldDir <- file.path(old$tempBaseDir[oldIx], old$tempDir[oldIx])
                               newDir <- file.path(data$tempBaseDir[newIx], data$tempDir[newIx])
                           },
                           'teleDir' = {
                               oldDir <- file.path(old$teleBaseDir[oldIx], old$teleDir[oldIx])
                               newDir <- file.path(data$teleBaseDir[newIx], data$teleDir[newIx])
                           }
                       )
                       if(dir.exists(oldDir)) {
                           next
                       }
                       if(dir.exists(newDir)) {
                           old[[d]][oldIx] <- data[[d]][newIx]
                           switch(
                               d,
                               'qaqcDir' =  {
                                   old$qaqcBaseDir[oldIx] <- data$qaqcBaseDir[newIx]
                               },
                               'projectDir' = {
                                   old$projectBaseDir[oldIx] <- data$projectBaseDir[newIx]
                               },
                               'tempDir' = {
                                   old$tempBaseDir[oldIx] <- data$tempBaseDir[newIx]
                               },
                               'teleDir' = {
                                   old$teleBaseDir[oldIx] <- data$teleBaseDir[newIx]
                               }
                           )
                           projUpdated <- c(projUpdated, proj)
                       }
                   }
                   # only update status if it is further down the line -
                   # don't undo progress
                   oldStatus <- which(QAQC_STATUS == old$qaqcStatus[oldIx])
                   newStatus <- which(QAQC_STATUS == data$qaqcStatus[newIx])
                   if(newStatus > oldStatus) {
                       old$qaqcStatus[oldIx] <- data$qaqcStatus[newIx]
                       projUpdated <- c(projUpdated, proj)
                   }
               }
               nUpdated <- length(projUpdated)
               projUpdated <- unique(projUpdated)
               # remove duplicates bc we only want to update specific values
               newToDrop <- data$PROJIX %in% old$PROJIX
               data <- data[!newToDrop, ]
               cat('Updated', nUpdated, 'log entries in', length(projUpdated),
                   'different projects (update="new")\n')
           },
           'all' = {
               oldToDrop <- old$PROJIX %in% data$PROJIX
               old <- old[!oldToDrop, ]
               cat('Updated log entries for', sum(oldToDrop), 'projects (update="all")\n')
           },
           'none' = {
               newToDrop <- data$PROJIX %in% old$PROJIX
               data <- data[!newToDrop, ]
               cat('Did not update log entries for', sum(newToDrop), 'projects in',
                   'new log data (update="none")\n')
           }
    )
    if(nrow(data) == 0) {
        data <- NULL
    }
    data <- bind_rows(old, data)
    data$PROJIX <- NULL
    pDNE <- !dir.exists(oldP)
    if(any(pDNE) && length(newP) != 0) {
        for(p in oldP[pDNE]) {
            newMatch <- basename(newP) == basename(p)
            if(any(newMatch)) {
                data$projectBaseDir[data$projectBaseDir == p] <- newP[newMatch][1]
            }
        }
    }
    qDNE <- !dir.exists(oldQ)
    if(any(qDNE) && length(newP) != 0) {
        for(q in oldQ[qDNE]) {
            newMatch <- basename(newQ) == basename(q)
            if(any(newMatch)) {
                data$qaqcBaseDir[data$qaqcBaseDir == q] <- newQ[newMatch][1]
            }
        }
    }
    write.csv(data, file=outfile, row.names=FALSE)
    invisible(outfile)
}

QAQC_STATUS <- c('NoData', 'NoQAQC', 'TimeChecked', 'ClipOnly', 'QAQCRun', 'QAQCReviewed', 'QAQCComplete')

checkValidStatus <- function(x) {
    if(is.data.frame(x)) {
        x$qaqcStatus <- checkValidStatus(x$qaqcStatus)
        return(x)
    }
    isMatch <- x %in% QAQC_STATUS
    if(all(isMatch)) {
        return(x)
    }
    isLowMatch <- tolower(x) %in% tolower(QAQC_STATUS)
    if(all(isLowMatch)) {
        for(i in which(!isMatch & isLowMatch)) {
            x[i] <- QAQC_STATUS[tolower(QAQC_STATUS) == tolower(x[i])]
        }
        return(x)
    }
    badVals <- x[!isLowMatch]
    warning(length(badVals), ' "qaqcStatus" values did not match standard levels (',
            paste0(QAQC_STATUS, collapse=','), 
            ')\nProjects with non-standard levels will be skipped')
    x
}

runQAQCReview <- function(data, issue=NULL, freqLims=c(30, Inf)) {
    # check input type
    INCHAR <- is.character(data)
    if(INCHAR && !file.exists(data)) {
        stop('File or directory ', data, ' does not exist.')
    }
    INDIR <- INCHAR && dir.exists(data)
    if(INCHAR) {
        INPATH <- data
        data <- readQLog(INPATH)
        if(INDIR && is.null(issue)) {
            issue <- readIssueLog(INPATH)
        }
    }
    if(isQaqcLog(data)) {
        INLOG <- TRUE
    } else if(any(grepl('TOL_', colnames(data))) &&
              all(c('UTC', 'wavLength') %in% colnames(data))) {
        INLOG <- FALSE
    } else {
        stop('Unknown input - not QAQC log or single deployment output')
    }
    if(is.null(issue)) {
        # template of issue log
        issueLog <- data.frame(
            UTC=NA,
            file=NA, #wav file
            value=NA, #freq for TOL, gap amt for GAP?
            projectName=NA,
            source=NA, #TOL, GAP
            comment=NA, # box
            issueChecked=NA,
            qaqcDate=NA # keep track of when we marked this?
        )
        issue <- issueLog[FALSE, ]
    }
    ui <- fluidPage(
        style = "padding: 0px;", # no gap in navbar
        navbarPage(
            id='main',
            'QAQC Time',
            # Data Page ####
            tabPanel(
                'Home',
                DTOutput('inData'),
                checkboxGroupInput('statusCheck', 
                                   choices=QAQC_STATUS, 
                                   selected=c('QAQCRun', 'QAQCReviewed'),
                                   label=NULL,
                                   inline=TRUE),
                fluidRow(
                    column(2,
                           actionButton('loadSelected', label='Load Selected',
                                        style='margin-top:24px;')
                    ),
                    column(4,
                           downloadButton('downloadLog', label='Download Log',
                                          style='margin-top:24px;')
                    ),
                    column(4,
                           selectInput('statusValue', label='Change QAQC Status',
                                       choices=QAQC_STATUS)
                    ),
                    column(2,
                           actionButton('changeStatus', label='Change',
                                        style='margin-top:24px;')
                    )
                ),
                h4('Current QAQC directory'),
                verbatimTextOutput('qaqcDir'),
                textInput('changeQaqcDir', label='Change base directory', value='', width='100%'),
                fluidRow(
                    column(10,
                           actionButton('changeDirButton', label='Change')
                    )
                )
            ),
            
            # Plot TOL ####
            tabPanel(
                'TOL',
                plotOutput('tolPlot',
                           brush = brushOpts(id = "tolBrush", fill = "#ccc", direction = "x")),
                sliderInput('timeSliderTol', label='Time Range', 
                            min=0, max=1, value=c(0, 1),
                            width='100%'),
                checkboxGroupInput('tolFreqs', choices=NULL, label='Frequency to Show',
                                   inline=TRUE),
                fluidRow(
                    column(10,
                           textAreaInput('tolComment', label='Comment', width='100%')
                    ),
                    column(2,
                           actionButton('tolLogIssue', label='Log Issue', width='100%', height='100%',
                                        style='font-weight:bold;margin-top:35px;')
                    )
                ),
                verbatimTextOutput('tolBrushOut')
            ),
            # Plot Gaps ####
            tabPanel(
                'Data Gaps',
                plotOutput('gapPlot',
                           brush = brushOpts(id='gapBrush')),
                sliderInput('timeSliderGap', label='Time Range',
                            min=0, max=1, value=c(0, 1),
                            width='100%'),
                fluidRow(
                    column(10,
                           textAreaInput('gapComment', label='Comment', width='100%')
                    ),
                    column(2,
                           actionButton('gapLogIssue', label='Log Issue', width='100%', height='100%',
                                        style='font-weight:bold;margin-top:35px;')
                    )
                ),
                verbatimTextOutput('gapBrushOut')
            ),
            # Plot TV ####
            tabPanel(
                'Temp Volt',
                plotOutput('tvPlot',
                           brush=brushOpts(id='tvBrush', direction='x')),
                fluidRow(
                    column(10,
                           textAreaInput('tvComment', label='Comment', width='100%')
                    ),
                    column(2,
                           actionButton('tvLogIssue', label='Log Issue', width='100%', height='100%',
                                        style='font-weight:bold;margin-top:35px;')
                    )
                ),
                verbatimTextOutput('tvBrushOut')
            ),
            # Issue Log ####
            tabPanel(
                'Issue Log',
                h4('Issue Log'),
                DTOutput('issueData'),
                fluidRow(
                    column(3,
                           actionButton('removeIssue',
                                        label='Remove Selected Row(s)')
                    ),
                    column(4,
                           downloadButton('downloadIssues', label='Download Issues')
                    )
                ),
                fluidRow(column(3, em('(only rows added during this session will be successfully removed)')))
            ),
            # Stop Page ####
            tabPanel(
                'Save and Exit',
                h4('Save any updates to Log & Issues before hitting "Stop App"'),
                fluidRow(
                    column(2, 
                           actionButton('saveLog', label='Save Log Data')
                    ),
                    column(5,
                           verbatimTextOutput('logSaveTime')
                    )
                ),
                fluidRow(
                    column(2, 
                           actionButton('saveIssues', label='Save Issues Data')
                    ),
                    column(5, verbatimTextOutput('issueSaveTime')
                    )
                ),
                actionButton('stopApp', label='Stop App', style='font-weight:bold;')
            )
        )
    )
    server <- function(input, output, session) {
        # Setup Reactives ####
        if(isFALSE(INLOG)) {
            appData <- reactiveValues(
                log=NULL,
                data=data,
                freqLevs=1,
                project='',
                issue=issue,
                rowLoaded=NULL,
                logSaveTime=NULL,
                issueSaveTime=NULL
            )
        } else {
            if('QAQCRun' %in% data$qaqcStatus) {
                loadIx <- which(data$qaqcStatus == 'QAQCRun')[1]
            } else if('QAQCReviewed' %in% data$qaqcStatus) {
                loadIx <- which(data$qaqcStatus == 'QAQCReviewed')[1]
            } else if('QAQCComplete' %in% data$qaqcStatus) {
                loadIx <- which(data$qaqcStatus == 'QAQCComplete')[1]
            } else {
                loadIx <- 1
            }
            appData <- reactiveValues(
                log=data,
                data=readQData(file.path(data$qaqcBaseDir[loadIx], data$qaqcDir[loadIx]), 
                               pattern=data$deviceId[loadIx]),
                freqLevs=1,
                project=paste0(data$projectName[loadIx], '_', data$deviceId[loadIx]),
                issue=issue,
                rowLoaded=loadIx,
                logSaveTime=NULL,
                issueSaveTime=NULL
            )
        }
        observeEvent(appData$data, {
            freqCols <- PAMscapes:::colsToFreqs(names(appData$data)[PAMscapes:::whichFreqCols(appData$data)])
            freqCols <- freqCols[freqCols >= freqLims[1] & freqCols <= freqLims[2]]
            olLevels <- PAMscapes:::getOctaveLevels('ol', freqRange=range(freqCols))
            freqCols <- freqCols[freqCols %in% olLevels$freqs]
            appData$freqLevs <- freqCols
            updateSliderInput(inputId='timeSliderTol',
                              min=min(appData$data$UTC),
                              max=max(appData$data$UTC),
                              value=range(appData$data$UTC),
                              timeFormat='%F')
            updateSliderInput(inputId='timeSliderGap',
                              min=min(appData$data$UTC),
                              max=max(appData$data$UTC),
                              value=range(appData$data$UTC),
                              timeFormat='%F')
            freqText <- makeHtmlColors(freqCols)
            updateCheckboxGroupInput(inputId='tolFreqs',
                                     choiceNames=lapply(freqText, HTML),
                                     choiceValues=freqCols,
                                     selected = freqCols, inline = TRUE)
        })
        observeEvent(input$loadSelected, {
            if(isFALSE(INLOG)) {
                showNotification('Button only active for QAQC logs')
                return(NULL)
            }
            logIx <- input$inData_rows_selected
            if(is.null(logIx)) {
                showNotification('No row selected')
                return(NULL)
            }
            projLoad <- appData$log$projectName[
                appData$log$qaqcStatus %in% input$statusCheck
            ][logIx]
            projIx <- which(appData$log$projectName == projLoad)
            deviceLoad <- appData$log$deviceId[
                appData$log$qaqcStatus %in% input$statusCheck
            ][logIx]
            # sometimes device is NA so only check this if we have to
            if(length(projIx) > 1) {
                projIx <- which(appData$log$projectName == projLoad &
                                    appData$log$deviceId == deviceLoad)
            }
            appData$data <- readQData(
                file.path(appData$log$qaqcBaseDir[projIx],
                          appData$log$qaqcDir[projIx]),
                pattern=appData$log$deviceId[projIx]
            )
            appData$project <- paste0(appData$log$projectName[projIx], '_',
                                      appData$log$deviceId[projIx])
            appData$rowLoaded <- projIx
            showNotification('Data load complete!')
        })
        # Render Table ####
        output$inData <- DT::renderDT({
            if(INLOG) {
                out <- appData$log[c('projectName', 'deviceId', 'qaqcStatus')]
                out <- out[out$qaqcStatus %in% input$statusCheck, ]
            } else {
                out <- appData$log[c('UTC', 'file')]
            }
            out
        },
        selection=list(mode='single'),
        options=list(dom='tip')
        )
        output$downloadLog <- downloadHandler(
            filename = function() {
                'QAQC_Log.csv'
            },
            content = function(file) {
                write.csv(appData$log, file, row.names=FALSE)
            }
        )
        observeEvent(input$stopApp, {
            stopApp()
        })
        observeEvent(input$changeStatus, {
            if(isFALSE(INLOG)) {
                showNotification('Only active for log data')
                return()
            }
            logIx <- input$inData_rows_selected
            if(is.null(logIx)) {
                showNotification('No row selected')
                return()
            }
            projLoad <- appData$log$projectName[
                appData$log$qaqcStatus %in% input$statusCheck
            ][logIx]
            projIx <- which(appData$log$projectName == projLoad)
            deviceLoad <- appData$log$deviceId[
                appData$log$qaqcStatus %in% input$statusCheck
            ][logIx]
            # sometimes device is NA so only check this if we have to
            if(length(projIx) > 1) {
                projIx <- which(appData$log$projectName == projLoad &
                                    appData$log$deviceId == deviceLoad)
            }
            appData$log$qaqcStatus[projIx] <- input$statusValue
        })
        output$qaqcDir <- renderText({
            text <- ''
            if(isFALSE(INLOG)) {
                return(text)
            }
            if(is.null(appData$data)) {
                text <- paste0(text, 'No QAQC data found in directory:\n')
            }
            text <- paste0(text,
                           'Project: ', appData$project)
            text <- paste0(text,
                           '\nBase: ', appData$log$qaqcBaseDir[appData$rowLoaded])
            text <- paste0(text,
                           '\nFolder: ', appData$log$qaqcDir[appData$rowLoaded])
            text
        })
        observeEvent(input$changeDirButton, {
            changeIx <- appData$log$qaqcBaseDir == appData$log$qaqcBaseDir[appData$rowLoaded]
            appData$log$qaqcBaseDir[changeIx] <- input$changeQaqcDir
            appData$data <- readQData(
                file.path(appData$log$qaqcBaseDir[appData$rowLoaded],
                          appData$log$qaqcDir[appData$rowLoaded]),
                pattern=appData$log$deviceId[appData$rowLoaded]
            )
            showNotification('Base directory changed!')
        })
        # Plot - TOL ####
        output$tolPlot <- renderPlot({
            if(is.null(appData$data)) {
                plot(x=1, y=1, type='n')
                text(x=1, y=1, label='No data loaded')
                return()
            }
            plotData <- PAMscapes:::toLong(appData$data)
            if(!is.null(input$tolFreqs)) {
                plotData <- dplyr::filter(plotData, frequency %in% input$tolFreqs)
            }
            if(inherits(input$timeSliderTol[1], 'POSIXct')) {
                plotData <- dplyr::filter(plotData, .data$UTC >= input$timeSliderTol[1] &
                                              .data$UTC <= input$timeSliderTol[2])
            }
            
            tRange <- range(plotData$UTC)
            plotLevels <- PAMscapes:::getOctaveLevels('ol', freqRange=range(plotData$frequency))
            plotData <- plotData[plotData$frequency %in% plotLevels$freqs, ]
            plotData <- plotData[!is.na(plotData$value), ]
            plotData$frequency <- factor(plotData$frequency, levels=appData$freqLevs)
            g <- ggplot(plotData, aes(x=UTC, y=value, color=frequency)) +
                geom_line() +
                scale_color_manual(values=scales::hue_pal()(length(appData$freqLevs)), 
                                   breaks=appData$freqLevs) +
                scale_x_datetime(limits=tRange, expand=c(0, 0)) +
                ggtitle(appData$project)
            if('channel' %in% names(plotData) &&
               length(unique(plotData$channel)) > 1) {
                g <- g +
                    facet_wrap(~channel, ncol=1)
            }
            g
        })
        # Brush - TOL ####
        output$tolBrushOut <- renderPrint({
            if(is.null(appData$data)) {
                return('No data loaded')
            }
            plotData <- PAMscapes:::toLong(appData$data)
            if(!is.null(input$tolFreqs)) {
                plotData <- dplyr::filter(plotData, frequency %in% input$tolFreqs)
            }
            plotLevels <- PAMscapes:::getOctaveLevels('ol', freqRange=range(plotData$frequency))
            plotData <- plotData[plotData$frequency %in% plotLevels$freqs, ]
            plotData <- plotData[!is.na(plotData$value), ]
            plotData$frequency <- factor(plotData$frequency, levels=appData$freqLevs)
            brushData <- PAMscapes:::toWide(brushedPoints(plotData, brush=input$tolBrush))
            # brushDara has channel hre
            # if(nrow(brushData) > 0) {
            #     brushFreqs <- names(brushData)[PAMscapes:::whichFreqCols(brushData)]
            # } else {
            #     brushFreqs <- NULL
            # }
            brushData <- brushData[c('UTC', 'file')]
            if(nrow(brushData) > 0) {
                brushData <- brushData[brushData$UTC %in% range(brushData$UTC), ]
            }
            freqVals <- paste0(input$tolFreqs, collapse=',')
            brushData$frequency <- rep(freqVals, nrow(brushData))
            brushData$comment <- rep(input$tolComment, nrow(brushData))
            print(brushData, width=Inf)
        })
        observeEvent(input$tolLogIssue, {
            plotData <- PAMscapes:::toLong(appData$data)
            if(!is.null(input$tolFreqs)) {
                plotData <- dplyr::filter(plotData, frequency %in% input$tolFreqs)
            }
            plotLevels <- PAMscapes:::getOctaveLevels('ol', freqRange=range(plotData$frequency))
            plotData <- plotData[plotData$frequency %in% plotLevels$freqs, ]
            plotData <- plotData[!is.na(plotData$value), ]
            plotData$frequency <- factor(plotData$frequency, levels=appData$freqLevs)
            brushData <- PAMscapes:::toWide(brushedPoints(plotData, brush=input$tolBrush))
            if(nrow(brushData) == 0) {
                showNotification('No data selected.')
                return(NULL)
            }
            # if(nrow(brushData) > 0) {
            #     brushFreqs <- names(brushData)[PAMscapes:::whichFreqCols(brushData)]
            # } else {
            #     brushFreqs <- NULL
            # }
            if('channel' %in% names(brushData)) {
                # brushChan <- unique(brushData$channel)
                source <- paste0('TOL_CH', brushData$channel[1])
            } else {
                # brushChan <- NULL
                source <- 'TOL'
            }
            brushData <- brushData[c('UTC', 'file')]
            brushData <- brushData[brushData$UTC %in% range(brushData$UTC), ]
            freqVals <- paste0(input$tolFreqs, collapse=',')
            brushData$value <- rep(freqVals, nrow(brushData))
            brushData$projectName <- appData$project
            brushData$source <- source
            brushData$comment <- rep(input$tolComment, nrow(brushData))
            brushData$issueChecked <- 'no'
            nowUTC <- Sys.time()
            attr(nowUTC, 'tzone') <- 'UTC'
            brushData$qaqcDate <- nowUTC
            if(nrow(appData$issue) == 0) {
                appData$issue <- brushData
            } else {
                appData$issue <- bind_rows(appData$issue, brushData)
            }
            showNotification('Issue Logged')
        })
        # Plot - Gap ####
        output$gapPlot <- renderPlot({
            if(is.null(appData$data)) {
                plot(x=1, y=1, type='n')
                text(x=1, y=1, label='No data loaded')
                return()
            }
            gapData <- distinct(appData$data[c('UTC', 'file', 'diffBetweenLength', 'timeToNext')])
            names(gapData)[3:4] <- c('Wav End to Next File (s)',
                                     'Time Between File Start (s)')
            gapData <- tidyr::pivot_longer(gapData, cols=c('Wav End to Next File (s)',
                                                           'Time Between File Start (s)'))
            if(inherits(input$timeSliderGap[1], 'POSIXct')) {
                gapData <- dplyr::filter(gapData, .data$UTC >= input$timeSliderGap[1] &
                                             .data$UTC <= input$timeSliderGap[2])
            }
            # units opts?
            ggplot(gapData, aes(x=UTC, y=.data$value)) +
                geom_line() +
                facet_wrap(~name, scales='free', ncol=1) +
                theme(strip.text.x = element_text(size=12)) +
                ggtitle(appData$project)
        })
        # Brush - Gap ####
        output$gapBrushOut <- renderPrint({
            if(is.null(appData$data)) {
                return('No data loaded')
            }
            
            gapData <- distinct(appData$data[c('UTC', 'file', 'diffBetweenLength', 'timeToNext')])
            names(gapData)[3:4] <- c('Wav End to Next File (s)',
                                     'Time Between File Start (s)')
            gapData <- tidyr::pivot_longer(gapData, cols=c('Wav End to Next File (s)',
                                                           'Time Between File Start (s)'))
            gapBrushData <- brushedPoints(gapData, brush=input$gapBrush, xvar='UTC', yvar='value')
            gapBrushData$comment <- rep(input$gapComment, nrow(gapBrushData))
            print(gapBrushData, width=Inf)
        })
        observeEvent(input$gapLogIssue, {
            gapData <- distinct(appData$data[c('UTC', 'file', 'diffBetweenLength', 'timeToNext')])
            names(gapData)[3:4] <- c('Wav End to Next File (s)',
                                     'Time Between File Start (s)')
            gapData <- tidyr::pivot_longer(gapData, cols=c('Wav End to Next File (s)',
                                                           'Time Between File Start (s)'))
            gapBrushData <- brushedPoints(gapData, brush=input$gapBrush, xvar='UTC', yvar='value')
            if(nrow(gapBrushData) == 0) {
                showNotification('No data selected.')
                return(NULL)
            }
            gapBrushData <- gapBrushData[c('UTC', 'file', 'value', 'name')]
            names(gapBrushData) <- c('UTC', 'file', 'value', 'source')
            gapBrushData$value <- as.character(round(gapBrushData$value, 3))
            gapBrushData$projectName <- appData$project
            gapBrushData$source <- paste0('GapPlot-', gapBrushData$source)
            gapBrushData$comment <- rep(input$gapComment, nrow(gapBrushData))
            gapBrushData$issueChecked <- 'no'
            nowUTC <- Sys.time()
            attr(nowUTC, 'tzone') <- 'UTC'
            gapBrushData$qaqcDate <- nowUTC
            gapBrushData <- gapBrushData[
                c('UTC', 'file', 'value', 'projectName', 'source', 'comment', 'issueChecked', 'qaqcDate')]
            if(nrow(appData$issue) == 0) {
                appData$issue <- gapBrushData
            } else {
                appData$issue <- bind_rows(appData$issue, gapBrushData)
            }
            showNotification('Issue Logged')
        })
        # Plot - TV ####
        output$tvPlot <- renderPlot({
            if(is.null(appData$data)) {
                plot(x=1, y=1, type='n')
                text(x=1, y=1, label='No data loaded')
                return()
            }
            if(!all(c('intBatt', 'temp') %in% colnames(appData$data))) {
                plot(x=1, y=1, type='n')
                text(x=1, y=1, label='No temperature / voltage data found')
                return()
            }
            tvCols <- c('UTC', 'intBatt', 'extBatt', 'temp')
            tvCols <- tvCols[tvCols %in% names(appData$data)]
            tvData <- distinct(appData$data[tvCols])
            plotQAQCTV(tvData, title=appData$project)
        })
        # Brush - TV ####
        output$tvBrushOut <- renderPrint({
            if(is.null(appData$data)) {
                return('No data loaded')
            }
            if(!all(c('intBatt', 'temp') %in% colnames(appData$data))) {
                return('No temperature / voltage data found')
            }
            tvCols <- c('UTC', 'file', 'intBatt', 'extBatt', 'temp')
            tvCols <- tvCols[tvCols %in% names(appData$data)]
            tvData <- distinct(appData$data[tvCols])
            tvBrushData <- brushedPoints(tvData, brush=input$tvBrush, xvar='UTC', yvar='temp')
            if(nrow(tvBrushData) > 0) {
                tvBrushData <- tvBrushData[tvBrushData$UTC %in% range(tvBrushData$UTC), ]
            }
            print(as_tibble(tvBrushData), width=Inf)
        })
        observeEvent(input$tvLogIssue, {
            if(is.null(appData$data)) {
                return()
            }
            if(!all(c('intBatt', 'temp') %in% colnames(appData$data))) {
                return()
            }
            tvCols <- c('UTC', 'file', 'intBatt', 'extBatt', 'temp')
            tvCols <- tvCols[tvCols %in% names(appData$data)]
            tvData <- distinct(appData$data[tvCols])
            tvBrushData <- brushedPoints(tvData, brush=input$tvBrush, xvar='UTC', yvar='temp')
            if(nrow(tvBrushData) == 0) {
                showNotification('No data selected')
                return()
            }
            tvBrushData <- tvBrushData[tvBrushData$UTC %in% range(tvBrushData$UTC), ]
            tvVals <- character(nrow(tvBrushData))
            if('intBatt' %in% names(tvBrushData)) {
                intVals <- paste0('IntBatt: ', tvBrushData[['intBatt']])
                tvVals <- paste(tvVals, intVals)
            }
            if('extBatt' %in% names(tvBrushData)) {
                extVals <- paste0('ExtBatt: ', tvBrushData[['extBatt']])
                tvVals <- paste(tvVals, extVals)
            }
            if('temp' %in% names(tvBrushData)) {
                tempVals <- paste0('Temp: ', tvBrushData[['temp']])
                tvVals <- paste(tvVals, tempVals)
            }
            tvBrushData <- tvBrushData[c('UTC', 'file')]
            tvBrushData$value <- tvVals
            tvBrushData$projectName <- appData$project
            tvBrushData$source <- 'TempVoltPlot'
            tvBrushData$comment <- rep(input$tvComment, nrow(tvBrushData))
            tvBrushData$issueChecked <- 'no'
            nowUTC <- Sys.time()
            attr(nowUTC, 'tzone') <- 'UTC'
            tvBrushData$qaqcDate <- nowUTC
            if(nrow(appData$issue) == 0) {
                appData$issue <- tvBrushData
            } else {
                appData$issue <- bind_rows(appData$issue, tvBrushData)
            }
            showNotification('Issue Logged')
            
        })
        # Issue Log ####
        output$issueData <- renderDT({
            arrange(appData$issue, appData$issue$qaqcDate)
        }, 
        server=FALSE,
        options=list(dom='rtip',
                     order=list(8, 'desc'))
        )
        observeEvent(input$removeIssue, {
            dropIx <- input$issueData_rows_selected
            if(is.null(dropIx)) {
                showNotification('No rows selected')
                return(NULL)
            }
            appData$issue <- appData$issue[-dropIx, ]
        })
        output$downloadIssues <- downloadHandler(
            filename = function() {
                'QAQC_Issues.csv'
            },
            content = function(file) {
                write.csv(appData$issue, file, row.names=FALSE)
            }
        )
        # Stop Page ####
        observeEvent(input$saveLog, {
            if(isFALSE(INDIR)) {
                showNotification('Saving only works when input is QAQC folder.')
                showNotification('Use Download button on "Home" page instead.')
                return()
            }
            trySave <- saveQLog(appData$log, dir=INPATH, update='all')
            if(is.null(trySave)) {
                showNotification('Log file appears to be open, cannot save')
                return()
            }
            appData$saveLogTime <- Sys.time()
        })
        observeEvent(input$saveIssues, {
            if(isFALSE(INDIR)) {
                showNotification('Saving only works when input is QAQC folder.')
                showNotification('Use Download button on "Issues" page instead.')
                return()
            }
            trySave <- saveIssueLog(appData$issue, dir=INPATH)
            if(is.null(trySave)) {
                showNotification('Issues file appears to be open, cannot save')
                return()
            }
            appData$saveIssueTime <- Sys.time()
        })
        output$logSaveTime <- renderText({
            if(is.null(appData$saveLogTime)) {
                out <- 'Log has not been saved this session'
            } else {
                out <- paste0('Log last saved ', appData$saveLogTime)
            }
            out
        })
        output$issueSaveTime <- renderText({
            if(is.null(appData$saveIssueTime)) {
                out <- 'Issues have not been saved this session'
            } else {
                out <- paste0('Issues last saved ', appData$saveIssueTime)
            }
            out
        })
    }
    runApp(shinyApp(ui=ui, server=server))
}

makeHtmlColors <- function(values) {
    cols <- scales::hue_pal()(length(values))
    text <- paste0('<div style="display:flex"><div style="color:', cols, ';font-weight:bold;">', values,'</div></div>')
    text
}

# Rename a wav file to a different time with same date formatting
wavRenamer <- function(inFile, outTime) {
    x <- basename(inFile)
    format <- c('pamguard', 'pampal', 'soundtrap', 'sm3', 'icListens1', 'icListens2', 'AMAR')
    for(f in format) {
        switch(
            f,
            'pamguard' = {
                pattern <- '(.*)([0-9]{8}_[0-9]{6}_[0-9]{3})(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%Y%m%d_%H%M%S'
                posix <- as.POSIXct(substr(date, 1, 15), tz = 'UTC', format = dateFormat) #OS3 then gsub .to_
                if(is.na(posix)) next
                millis <- as.numeric(substr(date, 17, 19)) / 1e3
                if(!is.na(posix)) {
                    break
                }
            },
            'pampal' = {
                pattern <- '(.*)([0-9]{14}_[0-9]{3})(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%Y%m%d%H%M%S'
                posix <- as.POSIXct(substr(date, 1, 14), tz = 'UTC', format = dateFormat)
                if(is.na(posix)) next
                millis <- as.numeric(substr(date, 16, 18)) / 1e3
                if(!is.na(posix)) {
                    break
                }
            },
            'soundtrap' = {
                pattern <- '(.*\\.)([0-9]{12})(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%y%m%d%H%M%S'
                posix <- as.POSIXct(date, format = dateFormat, tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'sm3' = {
                pattern <- '(.*\\_)([0-9]{8}_[0-9]{6})(Z?\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%Y%m%d_%H%M%S'
                posix <- as.POSIXct(date, format = dateFormat, tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'icListens1' = {
                pattern <- '(.*_)([0-9]{8}-[0-9]{6})(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%Y%m%d-%H%M%S'
                posix <- as.POSIXct(date, format = dateFormat, tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'icListens2' = {
                pattern <- '(.*_)([0-9]{6}-[0-9]{6})(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%y%m%d-%H%M%S'
                posix <- as.POSIXct(date, format = dateFormat, tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            },
            'AMAR' = {
                pattern <- '(.*)([0-9]{8}T[0-9]{6}Z)(\\.wav$)'
                date <- gsub(pattern, '\\2', x)
                dateFormat <- '%Y%m%dT%H%M%SZ'
                posix <- as.POSIXct(date, format=dateFormat, tz='UTC')
                millis <- 0
                if(!is.na(posix)) {
                    break
                }
            }
        )
    }
    if(is.na(posix)) {
        warning('Could not parse original file datetime')
        return(NULL)
    }
    
    if(f %in% c('pamguard', 'pampal')) {
        dateFormat <- gsub('%S', '%OS3', dateFormat)
        # OS3 truncates instead of rounds, so .9119999==.912 shows as .911
        outTime <- outTime + .0005 
        # print(dateFormat)
    } 
    
    newDate <- format(outTime, format=dateFormat)
    
    if(f %in% c('pamguard', 'pampal')) {
        # print(newDate)
        newDate <- gsub('\\.', '_', newDate)
    } 
    newFile <- gsub(pattern, paste0('\\1', newDate, '\\3'), inFile)
    list(file=inFile, time=outTime, filetime=newDate, newfile=newFile)
    list(inFile=inFile, newfile=newFile)
    newFile
}

splitWavFile <- function(file, time, outDir=NULL, suffix, writeOOB=FALSE, ext=TRUE, nTry=3, verbose=FALSE) {
    if(is.null(outDir)) {
        outDir <- dirname(file)
    }
    if(length(suffix) == 1) {
        suffix <- rep(suffix, 2)
    }
    header <- tuneR::readWave(file, header=TRUE)
    fileTime <- wavToTime(file)
    firstLength <- as.numeric(difftime(time, fileTime, units='secs')) * header$sample.rate
    # how to handle times not present in file
    if(isTRUE(writeOOB)) {
        if(firstLength > header$samples) {
            firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[1], '.wav')
            firstFile <- file.path(outDir, firstFile)
            warning('File ', basename(file), ' ends before time ', time, '.',
                    'Creating a copy named ', basename(firstFile))
            file.copy(from=file, to=firstFile)
            return(firstFile)
        }
        if(firstLength < 0) {
            firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[2], '.wav')
            firstFile <- file.path(outDir, firstFile)
            warning('File ', basename(file), ' starts after time ', time, '.',
                    'Creating a copy named ', basename(firstFile))
            file.copy(from=file, to=firstFile)
            return(firstFile)
        }
    }
    if(firstLength > header$samples) {
        warning('File ', basename(file), ' ends before time ', time)
        return(NULL)
    }
    if(firstLength < 0) {
        warning('File ', basename(file), ' starts after time ', time)
        return(NULL)
    }
    firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[1], '.wav')
    firstFile <- file.path(outDir, firstFile)
    
    firstTry <- 1
    if(file.exists(firstFile)) {
        firstHeader <- tuneR::readWave(firstFile, header=TRUE)
        # only read/write if existing length mismatch
        if(firstHeader$samples != firstLength) {
            warning('File ', basename(firstFile), ' appears to be wrong length, rewriting',
                    immediate. = TRUE)
            firstClip <- tuneR::readWave(file, from=1, to=firstLength, units='samples', toWaveMC=FALSE)
        } else {
            firstTry <- nTry + 1
        }
    } else {
        firstClip <- tuneR::readWave(file, from=1, to=firstLength, units='samples', toWaveMC=FALSE)
    }
    while(firstTry <= nTry) {
        if(verbose) {
            cat('Attempt', firstTry, 'to write first clip...\n')
        }
        firstWrite <- tuneR::writeWave(firstClip, firstFile, extensible=ext)
        checkFirstSize <- checkWavSize(firstFile)
        firstSmall <- checkFirstSize < 0.98
        if(isFALSE(firstSmall)) {
            break
        }
        firstTry <- firstTry + 1
    }
    suppressWarnings(rm(firstClip))
    gc()
    secondFile <- wavRenamer(basename(file), outTime=time)
    secondFile <- paste0(gsub('\\.wav', '', secondFile), suffix[2], '.wav')
    secondFile <- file.path(outDir, secondFile)
    secondTry <- 1
    if(file.exists(secondFile)) {
        secondHeader <- tuneR::readWave(secondFile, header=TRUE)
        if(secondHeader$samples != (header$samples - firstLength)) {
            warning('File ', basename(secondFile), ' appears to be wrong length, rewriting',
                    immediate. = TRUE)
            secondClip <- tuneR::readWave(file, from=firstLength+1, to=header$samples, units='samples', toWaveMC=FALSE)
        } else {
            secondTry <- nTry + 1
        }
    } else {
        secondClip <- tuneR::readWave(file, from=firstLength+1, to=header$samples, units='samples', toWaveMC=FALSE)
    }
    while(secondTry <= nTry) {
        if(verbose) {
            cat('Attempt', secondTry, 'to write second clip...\n')
        }
        secondwrite <- tuneR::writeWave(secondClip, filename=secondFile, extensible=ext)
        checkSecondSize <- checkWavSize(secondFile)
        secondSmall <- checkSecondSize < 0.98
        if(isFALSE(secondSmall)) {
            break
        }
        secondTry <- secondTry + 1
    }
    suppressWarnings(rm(secondClip))
    gc()
    checkFirstSize <- checkWavSize(firstFile)
    firstSmall <- checkFirstSize < 0.98
    if(firstSmall) {
        warning('File ', basename(firstFile), ' appears to be much smaller than expected, ',
                'likely that write failed and file is incomplete.', immediate.=TRUE)
    }
    checkSecondSize <- checkWavSize(secondFile)
    secondSmall <- checkSecondSize < 0.98
    if(secondSmall) {
        warning('File ', basename(secondFile), ' appears to be much smaller than expected, ',
                'likely that write failed and file is incomplete.', immediate.=TRUE)
    }
    c(firstFile, secondFile)
}

splitWavFast <- function(file, time, outDir=NULL, suffix, writeOOB=FALSE, ext=TRUE, nTry=3, verbose=FALSE) {
    if(is.null(outDir)) {
        outDir <- dirname(file)
    }
    if(length(suffix) == 1) {
        suffix <- rep(suffix, 2)
    }
    header <- fastReadWave(file, header=TRUE)
    fileTime <- wavToTime(file)
    firstLength <- as.numeric(difftime(time, fileTime, units='secs')) * header$sample.rate
    # how to handle times not present in file
    if(isTRUE(writeOOB)) {
        if(firstLength > header$samples) {
            firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[1], '.wav')
            firstFile <- file.path(outDir, firstFile)
            warning('File ', basename(file), ' ends before time ', time, '.',
                    'Creating a copy named ', basename(firstFile))
            file.copy(from=file, to=firstFile)
            return(firstFile)
        }
        if(firstLength < 0) {
            firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[2], '.wav')
            firstFile <- file.path(outDir, firstFile)
            warning('File ', basename(file), ' starts after time ', time, '.',
                    'Creating a copy named ', basename(firstFile))
            file.copy(from=file, to=firstFile)
            return(firstFile)
        }
    }
    if(firstLength > header$samples) {
        warning('File ', basename(file), ' ends before time ', time)
        return(NULL)
    }
    if(firstLength < 0) {
        warning('File ', basename(file), ' starts after time ', time)
        return(NULL)
    }
    firstFile <- paste0(gsub('\\.wav$', '', basename(file)), suffix[1], '.wav')
    firstFile <- file.path(outDir, firstFile)
    
    firstTry <- 1
    if(file.exists(firstFile)) {
        firstHeader <- fastReadWave(firstFile, header=TRUE)
        # only read/write if existing length mismatch
        if(firstHeader$samples != firstLength) {
            warning('File ', basename(firstFile), ' appears to be wrong length, rewriting',
                    immediate. = TRUE)
            firstClip <- PAMmisc::fastReadWave(file, from=0, to=firstLength/header$sample.rate)
        } else {
            firstTry <- nTry + 1
        }
    } else {
        firstClip <- PAMmisc::fastReadWave(file, from=0, to=firstLength/header$sample.rate)
    }
    while(firstTry <= nTry) {
        if(verbose) {
            cat('Attempt', firstTry, 'to write first clip...\n')
        }
        # firstWrite <- tuneR::writeWave(firstClip, firstFile, extensible=ext)
        audio::save.wave(firstClip, firstFile)
        checkFirstSize <- checkWavSize(firstFile)
        firstSmall <- checkFirstSize < 0.98
        if(isFALSE(firstSmall)) {
            break
        }
        firstTry <- firstTry + 1
    }
    suppressWarnings(rm(firstClip))
    gc()
    secondFile <- wavRenamer(basename(file), outTime=time)
    secondFile <- paste0(gsub('\\.wav', '', secondFile), suffix[2], '.wav')
    secondFile <- file.path(outDir, secondFile)
    secondTry <- 1
    if(file.exists(secondFile)) {
        secondHeader <- fastReadWave(secondFile, header=TRUE)
        if(secondHeader$samples != (header$samples - firstLength)) {
            warning('File ', basename(secondFile), ' appears to be wrong length, rewriting',
                    immediate. = TRUE)
            # secondClip <- tuneR::readWave(file, from=firstLength+1, to=header$samples, units='samples', toWaveMC=FALSE)
            secondClip <- PAMmisc::fastReadWave(file, from=(firstLength)/header$sample.rate)
        } else {
            secondTry <- nTry + 1
        }
    } else {
        # secondClip <- tuneR::readWave(file, from=firstLength+1, to=header$samples, units='samples', toWaveMC=FALSE)
        secondClip <- PAMmisc::fastReadWave(file, from=(firstLength)/header$sample.rate)
    }
    while(secondTry <= nTry) {
        if(verbose) {
            cat('Attempt', secondTry, 'to write second clip...\n')
        }
        # secondwrite <- tuneR::writeWave(secondClip, filename=secondFile, extensible=ext)
        audio::save.wave(secondClip, secondFile)
        checkSecondSize <- checkWavSize(secondFile)
        secondSmall <- checkSecondSize < 0.98
        if(isFALSE(secondSmall)) {
            break
        }
        secondTry <- secondTry + 1
    }
    suppressWarnings(rm(secondClip))
    gc()
    checkFirstSize <- checkWavSize(firstFile)
    firstSmall <- checkFirstSize < 0.98
    if(firstSmall) {
        warning('File ', basename(firstFile), ' appears to be much smaller than expected, ',
                'likely that write failed and file is incomplete.', immediate.=TRUE)
    }
    checkSecondSize <- checkWavSize(secondFile)
    secondSmall <- checkSecondSize < 0.98
    if(secondSmall) {
        warning('File ', basename(secondFile), ' appears to be much smaller than expected, ',
                'likely that write failed and file is incomplete.', immediate.=TRUE)
    }
    c(firstFile, secondFile)
}

clipStartEnd <- function(recDir, start=NULL, end=NULL, outDir=NULL) {
    # default to these two within same folder as recDir
    if(is.null(outDir)) {
        outDir <- recDir
    }
    if(!dir.exists(outDir)) {
        dir.create(outDir)
    }
    if(is.null(start) && is.null(end)) {
        return(NULL)
    }
    recFiles <- list.files(recDir, full.names=TRUE, pattern='wav$')
    alreadyClipped <- grepl('Pre-Deployment', basename(recFiles)) |
        grepl('Post-Deployment', basename(recFiles)) |
        grepl('Pre-Retrieval', basename(recFiles)) |
        grepl('Post-Retrieval', basename(recFiles))
    # remove these for now, we check again later if they are
    # the correct size
    recFiles <- recFiles[!alreadyClipped]
    
    if(length(recFiles) == 0) {
        warning('No wav files found in folder ', recDir, immediate.=TRUE)
        return(NULL)
    }
    recTimes <- wavToTime(recFiles)
    beforeWavs <- NULL
    if(!is.null(start)) {
        if(!inherits(start, 'POSIXct')) {
            start <- ymd_hms(start)
        }
        before <- recTimes <= start
        if(!any(before)) {
            warning('No file times were before selected start time of ', start, immediate.=TRUE)
        }
        # do start clip
        if(any(before)) {
            startIx <- max(which(before))
            beforeWavs <- splitWavFast(recFiles[startIx], time=start, outDir=outDir, 
                                       suffix=c('_Pre-Deployment', '_Post-Deployment'), ext=FALSE,
                                       writeOOB = TRUE)
            if(is.null(beforeWavs)) {
                warning('File ', basename(recFiles[startIx]), ' did not contain time ', start,
                        ', could not clip.', immediate.=TRUE)
            }
        }
    }
    endWavs <- NULL
    if(!is.null(end)) {
        if(!inherits(end, 'POSIXct')) {
            end <- ymd_hms(end)
        }
        after <- recTimes >= end
        if(!any(after)) {
            lastHeader <- fastReadWave(recFiles[length(recFiles)], header=TRUE)
            lastEnd <- recTimes[length(recTimes)] + lastHeader$samples / lastHeader$sample.rate
            if(as.numeric(difftime(lastEnd, end, units='secs')) > 0 ) {
                endIx <- length(recTimes)
            } else {
                warning('Last file ends before selected end time of ', end, immediate.=TRUE)
                endIx <- numeric(0)
            }
        } else {
            endIx <- min(which(after)) - 1
        }
        # do end clip
        if(length(endIx) != 0) {
            endWavs <- splitWavFast(recFiles[endIx], time=end, outDir=outDir, 
                                    suffix=c('_Pre-Retrieval', '_Post-Retrieval'), ext=FALSE,
                                    writeOOB=TRUE)
            if(is.null(endWavs)) {
                warning('File ', recFiles[endIx], ' did not contain time ', end,
                        ', could not clip.', immediate.=TRUE)
            }
        }
    }
    c(beforeWavs, endWavs)
}

checkWavSize <- function(file) {
    hdr <- try(PAMmisc::fastReadWave(file, header=TRUE))
    if(inherits(hdr, 'try-error')) {
        return(0)
    }
    expected <- hdr$samples  / 8 /1e6 * hdr$bits * hdr$channels
    actual <- file.size(file) / 1e6
    list(expected=expected, actual=actual)
    actual / expected
}

processClippingLog <- function(x, autosave=TRUE, log=TRUE) {
    baseDir <- NA
    if(is.character(x)) {
        if(dir.exists(x)) {
            baseDir <- x
        } else if(file.exists(x)) {
            baseDir <- dirname(x)
        } else {
            stop('Path ', x, ' does not exist')
        }
        if(isTRUE(autosave)) {
            on.exit(saveQLog(x, baseDir, update = 'new'))
        }
        x <- readQLog(x)
    }
    if(!isQaqcLog(x)) {
        stop('This is not in the expected QAQC Log format')
    }
    x$qaqcStatus <- checkValidStatus(x$qaqcStatus)
    toRun <- x$qaqcStatus %in% c('NoQAQC', 'TimeChecked')#, 'ClipOnly')
    noBase <- is.na(x$qaqcBaseDir) | is.na(x$projectBaseDir)
    if(any(noBase)) {
        warning(sum(noBase), ' projects (', printN(x$projectName[noBase]),
                ') are missing project or QAQC base directory, must be remapped',
                ' with "addNefscDirs"')
        toRun <- toRun & !noBase
    }
    if(!any(toRun)) {
        message('No more projects to run clipping on!')
        return(x)
    }
    if(!all(dir.exists(unique(x$projectBaseDir[toRun])))) {
        stop('Base recording directories do not exist - check path or remap')
    }
    if(!all(dir.exists(unique(x$qaqcBaseDir[toRun])))) {
        stop('Base QAQC directories do no exist - check path or remap')
    }
    
    pb <- txtProgressBar(min=0, max=sum(toRun), style=3)
    ix <- 0
    goodRuns <- character(0)
    noOut <- character(0)
    noOutBase <- character(0)
    noTime <- character(0)
    badTime <- character(0)
    warnClip <- character(0)
    for(i in which(toRun)) {
        # First check conditions for skipping ####
        if(is.na(x$qaqcDir[i])) {
            noOut <- c(noOut, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        outPath <- file.path(x$qaqcBaseDir[i], x$qaqcDir[i])
        if(!dir.exists(outPath)) {
            noOutBase <- c(noOutBase, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        
        if(is.na(x$usableStart[i]) || is.na(x$usableEnd[i])) {
            noTime <- c(noTime, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        if(is.na(parseQDate(x$usableStart[i])) || is.na(parseQDate(x$usableEnd[i]))) {
            badTime <- c(badTime, x$projectName[i])
            ix <- ix + 1
            setTxtProgressBar(pb, value=ix)
            next
        }
        thisName <- paste0(x$projectName[i], '_', x$deviceId[i])
        
        # Then try running the eval code ####
        # This saves outputs in outDir if its not NULL
        subPattern <- if(is.na(x$deviceId[i])) {
            NULL
        } else {
            paste0('^', x$deviceId[i])
        }
        tryEvalDep <- try(clipOneFolder(
            dir=file.path(x$projectBaseDir[i], x$projectDir[i]),
            excludeDirs=c('Post_Retrieval_Data', 'Pre_Deployment_Data'),
            timeRange=parseQDate(c(x$usableStart[i], x$usableEnd[i])),
            name=thisName,
            subPattern=subPattern,
            log=log,
            outDir=file.path(outPath, 'QAQC_Output')
        ))
        if(isTRUE(log)) {
            logFile <- file.path(outPath, 'QAQC_Output', paste0(thisName, '_Clipping_LogFile.txt'))
            f <- file(logFile)
            logLines <- readLines(f, warn=FALSE)
            close(f)
            startIx <- grepl('^Starting clipping', logLines)
            startIx <- max(which(startIx))
            logLines <- logLines[startIx:length(logLines)]
            hasWarn <- grepl('^Warning in', logLines)
            if(any(hasWarn)) {
                warnClip <- c(warnClip, x$projectName[i])
            }
        }
        if(is.null(tryEvalDep) || inherits(tryEvalDep, 'try-error')) {
            ix <- ix +1
            warning('Error running clipping project ', x$projectName[i],
                    ': ', attr(tryEvalDep, 'condition')$message)
            setTxtProgressBar(pb, value=ix)
            next
        }
        goodRuns <- c(goodRuns, x$projectName[i])
        x$qaqcStatus[i] <- 'ClipOnly'
        ix <- ix +1
        setTxtProgressBar(pb, value=ix)
    }
    if(length(goodRuns) > 0) {
        message('\nClipping successfully run for project(s): ', paste0(goodRuns, collapse=', '),
                '\nRemainder of QAQC cannot be completed until files are manually moved.')
    }
    if(length(noOut) > 0) {
        warning('Output directory for project(s) ', printN(noOut, Inf),
                ' does not exist')
    }
    if(length(noOutBase) > 0) {
        warning('Output directory for project(s) ', printN(noOutBase, Inf),
                ' does not exist (check base directory)')
    }
    if(length(noTime) > 0) {
        warning('Usable start or end times are not entered for project(s) ',
                printN(noTime, Inf), ', could not run clipping')
    }
    if(length(badTime) > 0) {
        warning('Usable start or end times could not be parsed for project(s) ',
                printN(badTime, Inf), ', could not run clipping')
    }
    if(length(warnClip) > 0) {
        warning('Warning occurred when clipping project(s) ', printN(warnClip, Inf),
                ', check the log file for details.')
    }
    x
}

clipOneFolder <- function(dir, timeRange, name=NULL, excludeDirs, subPattern, outDir=NULL, log=FALSE) {
    if(!dir.exists(dir)) {
        warning('Folder ', dir, ' does not exist')
        return(NULL)
    }
    if(!dir.exists(outDir)) {
        dir.create(outDir)
    }
    procStart <- Sys.time()
    on.exit({
        procEnd <- Sys.time()
        timeMin <- as.numeric(difftime(procEnd, procStart, units='mins'))
        cat('Clipping', name, 'processed in', round(timeMin, 1), 'minutes\n')
    })
    if(log) {
        logName <- paste0(name, '_Clipping_LogFile.txt')
        logCon <- file(file.path(outDir, logName), open='at')
        sink(file=logCon, type='message')
        sink(file=logCon, type='output')
        ow <- getOption('warn')
        options(warn=1)
        on.exit({
            options(warn=ow)
            sink()
            sink(type='message')
            close(logCon)
        },
        add=TRUE, after=TRUE)
        cat('\n------------------------------------------\n')
        cat('Starting clipping at',
            format(Sys.time(), '%Y-%m-%d %H:%M:%S'), '\n')
        cat('------------------------------------------\n')
        cat('Analyzing files in', dir, '\n---\n')
        cat('Analyzing project', name, '\n---\n')
    }
    
    dirName <- basename(dir)
    # wav, log.xml, csv&tf are for maybe calibration
    exts <- '\\.wav|\\.log\\.xml'
    # only going down one subfolder
    subDirs <- list.dirs(dir, full.names=TRUE, recursive=FALSE)
    # sometimes we split into FPOD/ST directories first
    hasST <- any(grepl('_ST$', subDirs))
    hasFPOD <- any(grepl('_FPOD$', subDirs))
    if(hasST && hasFPOD) {
        dir <- grep('_ST$', subDirs, value=TRUE)
        subDirs <- list.dirs(dir, full.names=TRUE, recursive=FALSE)
    }
    if(length(subDirs) == 1) {
        oneMore <- list.dirs(subDirs, full.names=TRUE, recursive=FALSE)
        if(length(oneMore) != 0) {
            subDirs <- oneMore
        }
    }
    keepDirs <- rep(TRUE, length(subDirs))
    for(e in excludeDirs) {
        keepDirs <- keepDirs & !grepl(e, basename(subDirs), ignore.case=TRUE)
    }
    subDirs <- subDirs[keepDirs]
    if(!is.null(subPattern)) {
        keepSub <- grepl(subPattern, basename(subDirs))
        if(!any(keepSub)) {
            warning('subPattern ', subPattern, ' did not match any subfolders',
                    ' in folder ', dir, immediate.=TRUE)
            keepSub <- rep(TRUE, length(keepSub))
        }
        subDirs <- subDirs[keepSub]
    }
    
    allFiles <- unlist(lapply(c(dir, subDirs), function(x) {
        list.files(x, pattern=exts, full.names=TRUE, recursive=FALSE)
    }))
    isWav <- grepl('\\.wav$', allFiles)
    if(!any(isWav)) {
        warning('No wav files found in folder ', dir, immediate. = TRUE)
        return(NULL)
    }
    wavFiles <- allFiles[isWav]
    wavBase <- unique(dirname(wavFiles))
    # fix case when UTC+4 and UTC folders exist keep only UTC
    if(length(wavBase) > 1 &&
       all(grepl('UTC', wavBase))) {
        keepBase <- grepl('UTC$', wavBase)
        if(any(keepBase)) {
            wavBase <- wavBase[keepBase]
            wavFiles <- wavFiles[dirname(wavFiles) %in% wavBase]
        }
    }
    if(length(wavBase) > 1) {
        warning('More than 1 folder of wav files was found within ', dir,
                ', use "subPattern" and/or "excludeDirs" to remove unnecessary',
                ' folders for this deployment.', immediate.=TRUE)
        return(NULL)
    }
    
    wavTimes <- wavToTime(wavFiles)
    if(is.null(timeRange)) {
        warning('Cannot clip files without "timeRange" values', immediate.=TRUE)
        return(NULL)
    }
    clipStart <- timeRange[1]
    clipEnd <- timeRange[2]
    if(clipEnd < clipStart) {
        warning('Clipping end is before clipping start, check for typos',
                immediate. = TRUE)
        return(NULL)
    }
    if(clipStart > max(wavTimes)) {
        warning('Clipping start time is after the end of all recording files, check for typos',
                immediate.=TRUE)
    }
    if(clipEnd < min(wavTimes)) {
        warning('Clipping end time is before start of all recording files, check for typos',
                immediate.=TRUE)
    }
    startWav <- which.min(wavTimes)
    diffStart <- as.numeric(difftime(wavTimes[startWav], clipStart, units='secs'))
    if(abs(diffStart) < 1) {
        clipStart <- NULL
    }
    
    endWav <- which.max(wavTimes)
    endHeader <- fastReadWave(wavFiles[endWav], header=TRUE)
    endTime <- wavTimes[endWav] + endHeader$samples / endHeader$sample.rate
    diffEnd <- as.numeric(difftime(clipEnd, endTime, units='secs'))
    if(abs(diffEnd) < 1) {
        clipEnd <- NULL
    }
    # if appears to already clipped
    if(is.null(clipStart) && is.null(clipEnd)) {
        doClipping <- FALSE
        return(TRUE)
    }
    clipFiles <- clipStartEnd(wavBase, clipStart, clipEnd, outDir=wavBase)
    if(all(is.null(clipFiles))) {
        warning('Clipping attempted but was not successful. Issues must be resolved before',
                ' QAQC can be completed.', immediate.=TRUE)
        return(NULL)
    } else {
        # warning('Clipped start/end to create files: ', paste0(basename(clipFiles), collapse=', '),
        #         '\nRemainder of QAQC cannot be completed until files are manually moved.', immediate. = TRUE)
    }
    TRUE
}

printN <- function(x, n=6, collapse=', ') {
    nItems <- length(x)
    if(nItems == 0) {
        return('')
    }
    if(nItems > n) {
        x <- c(x[1:n], paste0('... (', nItems-n, ' more not shown)'))
    }
    paste0(paste(x, collapse=collapse))
}

markHoursApart <- function(files, hours=2, ignoreClipping=TRUE) {
    times <- wavToTime(files)
    diff <- as.numeric(difftime(times, times[1], units='hours'))
    group <- floor(diff / hours)
    first <- c(TRUE, group[2:length(group)] != group[1:(length(group)-1)])
    # dont mark any files as FALSE if the only files affected would
    # be because of file clipping time changes - 2nd and last file
    if(isTRUE(ignoreClipping)) {
        nDrop <- sum(!first)
        if(nDrop <= 2) {
            first[2] <- TRUE
            first[length(first)] <- TRUE
        }
        # first[c(1, length(first))] <- TRUE
    }
    first
}

isFileWritable <- function(file) {
    if(!file.exists(file)) {
        return(TRUE)
    }
    isOpen <- suppressWarnings(try(file(file, open='r+'), silent=TRUE))
    if(inherits(isOpen, 'try-error')) {
        # warning('File ', file, ' appears to already be open, cannot write')
        return(FALSE)
    }
    close(isOpen)
    TRUE
}

makeCloudSecrets <- function() {
    smartSec <- tryCatch(
        system('gcloud secrets versions access latest --secret="taiki-api-key"', intern=TRUE), 
        warning = function(w) {
            warning('Could not access API key - ask Taiki for HELP! Warning-', w$message, call. = FALSE)
            return(NULL)
        },
        error = function(e) {
            warning('Could not access API key - ask Taiki for HELP! Error-', e$message, call.=FALSE)
            return(NULL)
        })
    list(
        smart_key = smartSec,
        pa_data_id = '212707250071436',
        ins_track_id = '2939021493069708',
        st_deployment_id = '8633482340525964',
        rt_tracking_id = '3627925053433740'
    )
}

# Adapted from original code by Chris Holbrook
vrl_to_csv <- function(vrl_file = NULL, 
                       out_dir = NULL, 
                       vdat_path = "vdat.exe") {
    # check to make sure vdat is installed and accessible
    vdat_ok <- suppressWarnings(system2(path.expand(vdat_path), args = "--version", stdout = FALSE, stderr = FALSE))
    # if(vdat_ok == 127) {
    if(vdat_ok != 0) {
        stop("vdat not found. Check path to vdat and make sure vdat software is installed and accessible to system")
    }
    #set out_dir to source file location if not given
    if(is.null(out_dir)) {
        out_dir <- dirname(vrl_file)
    }
    
    out_dir <- normalizePath(out_dir)
    
    #output path(s) and file name(s)
    out_file <- file.path(out_dir, 
                          gsub(".vrl|.VRL|.Vrl",".csv", basename(vrl_file)))
    if(file.exists(out_file)) {
        unlink(out_file)
    }
    #loop through files so that progress can be displayed
    
    # prepare vdat command
    cmd <- path.expand(file.path(vdat_path))
    
    # prepare arguments to command line call
    #args <- c("convert", "--format=csv.fathom", "--timec=default", paste("--output=", shQuote(out_dir)), shQuote(vrl_file))
    
    ftp <- data.frame(vrl_file = vrl_file,
                      output_file = out_file,
                      out_dir = out_dir,
                      vdat_cmd = cmd,
                      status = NA_real_,
                      stdout = NA_character_,
                      stderr = NA_character_)
    
    # loop through and extract all files
    for(i in 1:nrow(ftp)) {
        # start loop here- call each row of ftp table in order and collect output
        args <- c("convert", 
                  "--format=csv.fathom", 
                  "--timec=default", 
                  paste0("--output=", ftp[["out_dir"]][i]), ftp[["vrl_file"]][i])
        
        msg <- sys::exec_internal(cmd = cmd,
                                  args = args)
        ftp$status[i] <- msg$status
        ftp$stdout[i] <- rawToChar(msg$stdout)
        ftp$stderr[i] <- rawToChar(msg$stderr)
    }
    badStatus <- ftp$status != 0
    if(any(badStatus)) {
        warning('Conversion of file(s) ', 
                paste0(basename(ftp$vrl_file[badStatus]), collapse=','),
                ' failed with STDOUT: ', 
                paste0(basename(ftp$stdout[badStatus]), collapse=','),
                ' and STDERR: ',
                paste0(basename(ftp$stderr[badStatus]), collapse=',')
        )
    }
    ftp$file_size <- file.size(ftp$output_file)
    ftp
}

readVrlCsv <- function(x, type='TEMP', name='Temperature_C') {
    if(grepl('^VR2W', basename(x)) && type == 'TEMP') {
        return(data.frame())
    }
    result <- read.csv(x, skip=1, header=TRUE, stringsAsFactors = FALSE)
    typeColumn <- which(names(result) == 'RECORD.TYPE')
    if(length(typeColumn) == 0) {
        warning('File ', basename(x), ' does not appear to be a full VRL CSV offload')
        return(NULL)
    }
    timeColumn <- typeColumn + 1
    valueColumn <- typeColumn + 7
    result <- result[c(typeColumn, timeColumn, valueColumn)] 
    names(result) <- c('Parameter', 'Time_UTC', name)
    result <- dplyr::filter(result, Parameter == type)
    if(nrow(result) == 0) {
        warning('File ', basename(x), ' did not contain any ', type, ' data')
        return(NULL)
    }
    result$Parameter <- NULL
    result[[name]] <- as.numeric(result[[name]])
    result <- mutate(result,
                     Time_UTC = ymd_hms(Time_UTC),
                     Date = date(Time_UTC),
                     Month = month(Time_UTC),
                     Year = year(Time_UTC)
    )
    # result$Time_UTC <- ymd_hms(result$Time_UTC)
    result
}

# from telem folder, convert vrl if needed then read CSV
readVemcoFolder <- function(dir, vdat_exe, verbose=TRUE) {
    vrlFiles <- list.files(dir, full.names=TRUE, pattern='vrl$')
    vrlFiles <- vrlFiles[!grepl('RLD', basename(vrlFiles))]
    vrlFiles <- vrlFiles[!grepl('Duplicates', basename(vrlFiles))]
    
    vdatFiles <- list.files(dir, full.names=TRUE, pattern='vdat$')
    # no csv & vdat - idk if can
    # vrl - make new csv
    # vdat & csv - use csv
    
    # This shouldnt happen
    if(length(vrlFiles) > 1) {
        warning('More than 1 candidate VRL file (',
                paste0(basename(vrlFiles), collapse=','),
                ') in ', dir)
        return(NULL)
    }
    csvFiles <- list.files(dir, full.names=TRUE, pattern='csv$')
    csvFiles <- csvFiles[grepl('^VR', basename(csvFiles))]
    csvFiles <- csvFiles[!grepl('ReceiverLogs', basename(csvFiles))]
    # try seeing if theres just 1 CSV and it is correct (not null read)
    if(length(csvFiles) == 1) {
        result <- suppressWarnings(readVrlCsv(csvFiles))
        if(!is.null(result) &&
           nrow(result) == 0) {
            return(result)
        }
        if(!is.null(result)) {
            vemId <- gsub(' ', '_', basename(csvFiles))
            vemId <- strsplit(vemId, '_')[[1]][2]
            result$id <- vemId
            result$file <- basename(csvFiles)
            return(result)
        }
    }
    # Make new CSV - deletes old first
    if(length(vrlFiles) == 1) {
        # these dont have temp so dont try
        if(grepl('^VR2W', basename(vrlFiles))) {
            return(data.frame())
        }
        if(verbose) {
            cat('Converting VRL to CSV...\n')
        }
        vrl_to_csv(vrlFiles, vdat_path=vdat_exe)
        csvFiles <- list.files(dir, full.names=TRUE, pattern='csv$')
        csvFiles <- csvFiles[grepl('^VR', basename(csvFiles))]
        csvFiles <- csvFiles[!grepl('ReceiverLogs', basename(csvFiles))]
    }
    if(length(csvFiles) == 0) {
        warning('No CSV files or succesfully converted VRL files in ', dir)
        return(NULL)
    }
    if(length(csvFiles) > 1) {
        warning('More than 1 candidate CSV file (',
                paste0(basename(csvFiles), collapse=','),
                ') in ', dir)
        return(NULL)
    }
    result <- readVrlCsv(csvFiles)
    if(is.null(result)) {
        warning('Problem reading temperature from VEMCO folder ', dir)
    }
    vemId <- gsub(' ', '_', basename(csvFiles))
    vemId <- strsplit(vemId, '_')[[1]][2]
    result$id <- vemId
    result$file <- basename(csvFiles)
    result
}

filterTempData <- function(x, dateCol, format='%Y-%m-%d', start, end) {
    x$DATEFILTER <- as.Date(x[[dateCol]], format=format)
    x <- filter(x, DATEFILTER >= start, DATEFILTER <= end)
    x$DATEFILTER <- NULL
    x
}

rerunOneTemperature <- function(x, ix=NULL, dir=NULL, type=c('soundtrap', 'vemco'), 
                                vdat=file.path('Z:/CODE_LIBRARY/R/QAQC','vdat.exe')) {
    if(nrow(x) > 1) {
        if(is.null(ix)) stop('no')
        if(is.character(ix)) {
            ix <- which(x$projectName == ix)
        }
        x <- x[ix, ]
    }
    type <- match.arg(type)
    #
    deploymentDate <- as.Date(x$deploymentDate, format = "%Y-%m-%d")
    if(is.na(deploymentDate)) {
        deploymentDate <- as.Date(x$deploymentDate, format = "%m/%d/%Y")
    }
    thirdDay <- deploymentDate + 2 # to allow of logger acclimating
    recoveryDate <-  as.Date(x$recoveryDate, format = "%Y-%m-%d")
    if(is.na(recoveryDate)) {
        recoveryDate <- as.Date(x$recoveryDate, format = "%m/%d/%Y")
    }
    secondLastDay <- recoveryDate - 1
    #
    # deploymentDate <- as.Date(x$deploymentDate, format = "%Y-%m-%d")
    # thirdDay <- deploymentDate + 2 # to allow of logger acclimating
    # recoveryDate <-  as.Date(x$recoveryDate, format = "%Y-%m-%d")
    # secondLastDay <- recoveryDate - 1
    if(is.na(thirdDay) | is.na(secondLastDay)) {
        stop('NA days')
    }
    thisName <- paste0(x$projectName, '_', x$deviceId)
    thisTempDir <- file.path(x$tempBaseDir, x$tempDir)
    switch(type,
           'soundtrap' = {
               if(is.null(dir)) {
                   dir <- file.path(x$projectBaseDir, x$projectDir)
               }
               logFiles <- list.files(dir, pattern='xml$', recursive=TRUE)
               data <- processSoundtrapLogs(logFiles)
               data <- distinct(rename(data, 'UTC' = 'fileTime')[c('UTC', 'temp')])
               names(data) <- c('Datetime_UTC', 'Internal_temp_C')
               data$Datetime_UTC <- format(data$Datetime_UTC, format='%m-%d-%Y_%H:%M:%S')
               stTempFile <- file.path(thisTempDir, paste0(thisName, '_ST_Internal_temp.csv'))
               write.csv(data, file=stTempFile, row.names=FALSE)
               filtTempFile <- file.path(thisTempDir, paste0(thisName, '_Filtered_ST_Temp_data.csv'))
               data <- filterTempData(data, 
                                      dateCol='Datetime_UTC',
                                      format='%m-%d-%Y',
                                      start=thirdDay, end=secondLastDay)
               write.csv(data, file=filtTempFile, row.names=FALSE)
           },
           'vemco' = {
               if(is.null(dir)) {
                   dir <- file.path(x$teleBaseDir, x$teleDir)
               }
               data <- readVemcoFolder(dir, vdat_exe=vdat)
               if(is.null(data)) {
                   stop('no vemco data')
               }
               vemId <- data$id[1]
               data$id <- NULL
               vemName <- gsub(x$deviceId, vemId, thisName)
               vemTempFile <- file.path(thisTempDir, paste0(vemName, '_Filtered_VEMCO_Temp_data.csv'))
               data <- distinct(data)
               data <- filterTempData(data, dateCol='Time_UTC', 
                                      start=thirdDay, end=secondLastDay)
               data$Time_UTC <- format(data$Time_UTC, format='%Y-%m-%d %H:%M:%S')
               write.csv(data, file=vemTempFile, row.names=FALSE)
           }
    )
    data
}
