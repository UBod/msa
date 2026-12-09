convertAlnRows <- function(rows, type)
{
    version <- rows[1]

    if (length(rows) < 3 ||
        ##!identical(grep("^CLUSTAL", rows[1L]), 1L) ||
        !identical(sub("^\\s+$", "", rows[2:3]), c("", "")))
        stop("There is an invalid aln file!")

    rows <- tail(rows, -3)
    rows <- sub("^(\\S+\\s+\\S+)\\s*\\d*$", "\\1", rows)

    markupPattern <- "^(\\s|\\*|:|\\.)*$"

    markupLines <- grep(markupPattern, rows, perl=TRUE)
    alnLines <- gaps(as(markupLines, "IRanges"), start=1, end=length(rows))
    nseq <- unique(width(alnLines))

    if (length(nseq) != 1)
        stop("There are missing alignment rows!")

    rows <- extractROWS(rows, alnLines)
    spaces <- regexpr("\\s+", rows)
    ids <- substr(rows, 1L, spaces - 1L)
    nsplits <- length(rows) %/% nseq

    if (!identical(ids, rep.int(head(ids, nseq), nsplits)))
        stop("The alignment rows are out of order!")

    alns <- substr(rows, spaces + attr(spaces, "match.length"), nchar(rows))

    chrs <- structure(do.call(paste,
                              c(split(alns, rep(seq_len(nsplits),
                                                each=nseq)), sep="")),
                      names=head(ids, nseq))

    if (type == "dna") {
        alignment_class <- "MsaDNAMultipleAlignment"
        unmasked <- DNAStringSet(chrs)
    } else if (type == "rna") {
        alignment_class <- "MsaRNAMultipleAlignment"
        unmasked <- RNAStringSet(chrs)
    } else if (type == "protein") {
        alignment_class <- "MsaAAMultipleAlignment"
        unmasked <- AAStringSet(chrs)
    }
    
    out <- new(alignment_class,
               unmasked=unmasked,
               rowmask=as(IRanges(), "NormalIRanges"),
               colmask=as(IRanges(), "NormalIRanges"),
               version=version)
}
