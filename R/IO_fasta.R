#' Read a fasta or fasta.gz file
#'
#' @param fastaFname A character vector. The .fasta filenames to read. Calls awk. [no default]
#' @param saveFnames Logical value. Include a fastaFname column in the output? [TRUE]
#' @param namesOnly Logical value. If true, will return only the seqId column. Calls samtools faidx.
#' @param awkBin Character value. Where to find awk [system("which awk", intern=TRUE)]
#' @param gzipBin Character value. Where to find gzip. [system("which gzip", intern=TRUE)]
#' @returns A data.table with .fasta flavour.
#' @description
#' Calls awk normally, and samtools faidx is namesOnly==TRUE. Calls gzip if the filename ends in ".gz".
#' @export
readFasta <- function(
    fastaFname,  #fastaFname=c("/data/gpfs/projects/punim1869/shared_data/misc_sequence/btr_btrLike_queries_Morex_GP.fasta","/data/gpfs/projects/punim1869/shared_data/misc_sequence/btr_btrLike_queries_Morex_GP.fasta"); fn <- fastaFname[1]
    saveFnames=TRUE,
    namesOnly=FALSE,
    awkBinary=system("which awk", intern=TRUE)
){
  if(namesOnly){
    getFai(fastaFname)[,.(seqId)]
  } else {
    tf <- tempfile(fileext=".tsv")
    out <- ldtply(fastaFname,function(fn){
      catBashArg <- if(grepl("\\.gz^",fn)){ "gunzip -c" } else { "cat" }
      command <- paste0(catBashArg," ",fn," | ", awkBinary , " '" , aScriptFasta2tbl , "' ")
      o <- fread(cmd=command,header=F,col.names=c("seqId","seq"),sep="\t")
      if(saveFnames){ o[,fastaFname:=fn] }
      o
    })
    unlink(tf)
    return(out[])
  }
}




#' Write a fasta or fasta.gz file
#' @param fasta A .fasta-flavoured data.table.
#' @param fastaFname A character vector. The .fasta filenames to write. If NULL will use the deparsed/substituted variable name given as the arg to `fasta` [NULL]
#' @param gzip Logical value. Create gzipped outpit? Calls gzip via R's native gzfile() interface. [FALSE]
#' @param nameCol Character value. The column to take fasta header names from. ["seqId"]
#' @returns NULL
#' @description
#' Calls awk. Note this writes all the given fasta-dts into ONE file, i.e., if you writeFasta(readFasta(someFastaFileNames)) you will concatenate all the someFastaFileNames into one output.
#' @export
writeFasta <- function(
    seqDT,
    outFastaFname = NULL,
    gzip = F,
    nameCol = "seqId"
){
  is_seqDT(seqDT,croak = T)
  gzExt <-   if(gzip==TRUE){".gz"}else{""}
  if(argNotGiven(outFastaFname)){outFastaFname <- paste0(deparse(substitute(seqDT)),".fasta",gzExt)}
  fileCon <- if (gzip) {
    gzfile(outFastaFname, open = "w")
  } else {
    file(outFastaFname, open = "w")
  }
  on.exit(close(fileCon))
  nms <- seqDT[[nameCol]]
  sqs <- seqDT[["seq"]]
  chunkStarts <- seq(1, length(nms), by = 1e5)
  for (s in chunkStarts) {
    idx <- s:min(s + 1e5 - 1, length(nms))
    writeLines(
      c(rbind(paste0(">", nms[idx]), sqs[idx])),
      fileCon
    )
  }
}
