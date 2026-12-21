# lib_grouping.R - hypergraph-modularity optimiser used for BOTH the submodule merge (step 3) and the
# group layer (step 6). Verbatim copy of the code that produced the published submodules and groups.
# Edge table H: data.table(ei, mi, c, d, U): hyperedge ei touches unit mi with c of its d genes, support U.
# Q = (W_int + sum_e w_e * eta(c/d) - gamma * expected) / W, eta = c/d if c > d/2 else 0 (linear, tau = 1).
# optimiseG: greedy agglomeration, then local moving with set.seed(restart) for restarts 1..5; best Q kept.
# Global variables M (number of units) and Adj (unit adjacency) must be set before build_S / optimiseG.
suppressMessages({library(data.table); library(Matrix); library(igraph)})
etaV <- function(c, d) ifelse(c > d/2, c/d, 0)
fdV <- function(d, p) { r <- 0; for (cc in (floor(d/2)+1):d) r <- r + (cc/d) * dbinom(cc, d, p); r }
Nnull <- function(S, pg) { pg <- pg[pg > 0]; s <- 0; for (k in seq_len(nrow(S$Wd))) s <- s + S$Wd$Wd[k]*sum(fdV(S$Wd$d[k], pg)); s }
grp_vec <- function(x, memb) { v <- numeric(M); t <- tapply(x, memb, sum); v[as.integer(names(t))] <- t; v }
grpAdj <- function(memb) { Z <- sparseMatrix(i=seq_len(M), j=memb, x=1, dims=c(M, M)); as.matrix(t(Z) %*% (Adj*1) %*% Z) > 0 }
still_conn <- function(ms) length(ms) <= 1 || components(graph_from_adjacency_matrix(Adj[ms, ms, drop=FALSE], mode="undirected"))$no == 1
# H: data.table(ei, mi, c, d, U); weight w = U^2 (hypergraph) or U (pairwise)
build_S <- function(H, wfun, gamma) {
  e <- unique(H[, .(ei, d, U)]); e[, w := wfun(U)]
  em <- merge(H[, .(ei, mi, c)], e[, .(ei, d, w)], by = "ei")
  volm <- numeric(M); v <- em[, .(v = sum(w*c)), by = mi]; volm[v$mi] <- v$v
  Wd <- e[, .(Wd = sum(w)), by = d]
  ne <- em[, .N, by = ei]; cx <- sort(ne[N >= 2, ei]); cr <- em[ei %in% cx]; cr[, r := match(ei, cx)]
  list(W = sum(e$w), Wd = Wd, Vtot = sum(e$w*e$d), volm = volm, cr = cr[, .(r, mi, c, d, w)], nr = length(cx),
       Wint = sum(e$w) - sum(e[ei %in% cx, w]), gamma = gamma, n_edges = nrow(e), n_cross = length(cx)) }
QH <- function(S, memb) { x <- S$cr[, .(c = sum(c)), by = .(r, g = memb[mi], d, w)]; volg <- tapply(S$volm, memb, sum)
  (S$Wint + x[, sum(w*etaV(c, d))] - S$gamma*Nnull(S, volg/S$Vtot))/S$W }
greedyG <- function(S, memb) {
  volg <- grp_vec(S$volm, memb); GA <- grpAdj(memb); X <- S$cr[, .(c = sum(c)), by = .(r, g = memb[mi], d, w)]
  repeat {
    pr <- X[X, on = "r", allow.cartesian = TRUE, nomatch = 0][g < i.g]; if (!nrow(pr)) break
    pr[, dO := w*(etaV(c + i.c, d) - etaV(c, d) - etaV(i.c, d))]
    cd <- pr[, .(dO = sum(dO)), by = .(A = g, B = i.g)]; cd <- cd[GA[cbind(A, B)]]; if (!nrow(cd)) break
    pA <- volg[cd$A]/S$Vtot; pB <- volg[cd$B]/S$Vtot; dN <- 0
    for (k in seq_len(nrow(S$Wd))) { dd <- S$Wd$d[k]; dN <- dN + S$Wd$Wd[k]*(fdV(dd, pA + pB) - fdV(dd, pA) - fdV(dd, pB)) }
    cd[, dQ := (dO - S$gamma*dN)/S$W]; b <- cd[which.max(dQ)]; if (b$dQ <= 1e-12) break
    X[g == b$B, g := b$A]; X <- X[, .(c = sum(c)), by = .(r, g, d, w)]
    volg[b$A] <- volg[b$A] + volg[b$B]; volg[b$B] <- 0
    GA[b$A, ] <- GA[b$A, ] | GA[b$B, ]; GA[, b$A] <- GA[b$A, ]; GA[b$B, ] <- FALSE; GA[, b$B] <- FALSE; GA[b$A, b$A] <- TRUE
    memb[memb == b$B] <- b$A }
  memb }
local_moveG <- function(S, memb, seed) { set.seed(seed); cr <- S$cr; agg <- cr[, .(c = sum(c)), by = .(r, g = memb[mi])]
  Cm <- matrix(0, S$nr, M); Cm[cbind(agg$r, agg$g)] <- agg$c
  dr <- cr[, .(d = d[1], w = w[1]), by = r][order(r)]; Em <- split(cr[, .(r, c)], cr$mi); volg <- grp_vec(S$volm, memb); moved <- TRUE; npass <- 0
  while (moved && npass < 50) { moved <- FALSE; npass <- npass + 1
    for (m in as.integer(names(Em))[sample.int(length(Em))]) { if (!any(Adj[m, ])) next; e <- Em[[as.character(m)]]; A <- memb[m]; rr <- e$r; cm <- e$c; dd <- dr$d[rr]; ww <- dr$w[rr]
      rest <- setdiff(which(memb == A), m); if (!still_conn(rest)) next
      cand <- setdiff(unique(memb[Adj[m, ]]), A); emp <- setdiff(seq_len(M), unique(memb))[1]; if (length(rest) && !is.na(emp)) cand <- c(cand, emp); if (!length(cand)) next
      cA <- Cm[rr, A]; base <- etaV(cA - cm, dd) - etaV(cA, dd); pm <- S$volm[m]/S$Vtot; pA <- volg[A]/S$Vtot; best <- 0; bB <- NA
      for (B in cand) { cB <- Cm[rr, B]; dO <- sum(ww*(base + etaV(cB + cm, dd) - etaV(cB, dd))); pB <- volg[B]/S$Vtot; dN <- 0
        for (k in seq_len(nrow(S$Wd))) { d2 <- S$Wd$d[k]; dN <- dN + S$Wd$Wd[k]*(fdV(d2, pA-pm) + fdV(d2, pB+pm) - fdV(d2, pA) - fdV(d2, pB)) }
        dQ <- (dO - S$gamma*dN)/S$W; if (dQ > best + 1e-12) { best <- dQ; bB <- B } }
      if (!is.na(bB)) { Cm[rr, A] <- Cm[rr, A] - cm; Cm[rr, bB] <- Cm[rr, bB] + cm; volg[A] <- volg[A] - S$volm[m]; volg[bB] <- volg[bB] + S$volm[m]; memb[m] <- bB; moved <- TRUE } } }
  memb }
optimiseG <- function(S, restarts = 5) {
  g0 <- greedyG(S, seq_len(M)); best <- NULL
  for (s in seq_len(restarts)) { memb <- g0; q <- QH(S, memb)
    repeat { m2 <- greedyG(S, local_moveG(S, memb, s)); q2 <- QH(S, m2); if (q2 <= q + 1e-12) break; memb <- m2; q <- q2 }
    if (is.null(best) || q > best$q) best <- list(memb = memb, q = q) }
  best$memb <- as.integer(factor(best$memb)); best }
# adjacency = modules sharing at least one cross-module edge (no bootstrap constraint)
cooc_adj <- function(H) { A <- matrix(FALSE, M, M); x <- unique(H[, .(ei, mi)]); y <- x[x, on = "ei", allow.cartesian = TRUE][mi < i.mi]
  A[cbind(y$mi, y$i.mi)] <- TRUE; A <- A | t(A); A }
