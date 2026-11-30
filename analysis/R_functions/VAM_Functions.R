## redefine function to work on  genes nomatter mouse or human
createGeneSetCollection_mouse_human <- function (gene.ids, gene.set.collection, min.size = 1, max.size) {
  if (min.size < 1) {
    stop("Invalid min.size value! Must be 1 or greater.")
  }
  if (!missing(max.size)) {
    if (max.size < min.size) {
      stop("max.size cannot be less than min.size!")
    }
  }
  num.genes = length(gene.ids)
  if (num.genes < 1) {
    stop("gene.ids must contain at least one genes!")
  }
  num.gene.sets = length(gene.set.collection)
  if (num.gene.sets < 1) {
    stop("gene.set.collection must contain at least one gene set!")
  }
  num.sets = length(gene.set.collection)
  set.names = names(gene.set.collection)
  gene.set.indices = list()
  for (i in 1:num.sets) {
    set.ids = gene.set.collection[[i]]
    set.ids2 <- gene.ids[which(toupper(gene.ids) %in% toupper(set.ids))]
    set.ids3 <- set.ids[which(toupper(set.ids) %in% toupper(set.ids2) )]
    set.ids <- set.ids2[match(toupper(set.ids3),toupper(set.ids2))]
    set.indices = unlist(sapply(set.ids, function(x) {
      which(gene.ids == x)
    }))
    set.size = length(set.indices)
    if (set.size < min.size) {
      next
    }
    if (!missing(max.size)) {
      if (set.size > max.size) {
        next
      }
    }
    current.index = length(gene.set.indices) + 1
    gene.set.indices[[current.index]] = set.indices
    names(gene.set.indices)[current.index] = set.names[i]
  }
  return(gene.set.indices)
}










