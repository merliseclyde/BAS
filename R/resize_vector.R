# Copyright (c) 2025 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html

# Internal wrapper for the C function resizeVector() in src/resizeVectors.c,
# which the samplers use to grow and shrink their output vectors; it is used
# only to test resizeVector() from R (tests/testthat/test-resize-vector.R).
#
# Like length<-, it returns x with length n: elements are dropped when
# shrinking, and the new elements are NA (vectors), NULL (lists) or 00 (raw)
# when growing.  Names are kept, with "" for the new elements as for
# length<-; other attributes, such as dim and class, are dropped, as for
# x[1:n].
# x is returned unchanged if it already has length n.
.resize_vector <- function(x, n) {
  .Call(C_resize_vector, x, n)
}
