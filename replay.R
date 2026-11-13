# Regenerate eleven columns of the supplementary Table_1.xlsx of PMC12172631 in base R.
#
# The five LDL columns are ordinary R: set.seed(123) followed by runif() calls. Age, BMI and the
# four 0/1 columns Male, Hyperlipemia, Diabetes and Coronary.heart.disease are NumPy's seed-123
# stream, so R has to imitate NumPy for them:
#   1. NumPy's np.random.seed(123) initialises the Mersenne Twister with init_genrand(123), whereas
#      R's set.seed() scrambles the seed first. The script computes init_genrand(123) and loads
#      that state into .Random.seed.
#   2. NumPy's random_sample() combines two 32-bit outputs into one 53-bit double (u53 below).
#   3. NumPy's legacy normal() is the polar Box-Muller method with one cached value (gauss below).
# Sheet row i takes element ROWS[i] of every vector of length N = 564: elements 1-64 for Group1 and
# 144-345 for Group2 (1-based), see replay.py.
#
# Run:  Rscript replay.R      (base R only; exits non-zero if a claimed cell differs, or a cell listed as
#                              not reproduced matches)

pub <- read.csv("Table_1_sheet1.csv", encoding = "UTF-8", stringsAsFactors = FALSE)
N <- 564
rows <- c(1:64, 144:345)
stopifnot(nrow(pub) == length(rows))

# --- LDL columns: R's own generator ----------------------------------------------------------
set.seed(123)
PreLDL  <- runif(N, 1, 6)
PostLDL <- runif(N, 1, 6)
MinLDL  <- pmin(PreLDL, PostLDL) - runif(N, 0.01, 0.5)
MaxLDL  <- pmax(PreLDL, PostLDL) + runif(N, 0.01, 0.5)
MeanLDL <- runif(N, MinLDL, MaxLDL)

# --- Age and BMI: NumPy's seed-123 stream, rebuilt in R -------------------------------------
mul32 <- function(a, x) {          # (a * x) mod 2^32 in exact double arithmetic
  ah <- a %/% 65536; al <- a %% 65536
  ((al * x) %% 2^32 + ((ah * x) %% 65536) * 65536) %% 2^32
}
init_genrand <- function(s) {
  mt <- numeric(624); mt[1] <- s
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))   # x ^ (x >> 30)
    mt[i] <- (mul32(1812433253, x) + (i - 1)) %% 2^32
  }
  mt
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1)                                             # creates .Random.seed with the right kind code
mt <- init_genrand(123)
.Random.seed <- c(.Random.seed[1], 624L, as.integer(ifelse(mt >= 2^31, mt - 2^32, mt)))   # mti = 624

u53 <- function(n) {
  y <- round(runif(2 * n) * 2^32)                       # the raw 32-bit outputs
  a <- y[c(TRUE, FALSE)] %/% 32; b <- y[c(FALSE, TRUE)] %/% 64
  (a * 67108864 + b) / 9007199254740992
}
cache <- NULL
gauss <- function() {
  if (!is.null(cache)) { g <- cache; cache <<- NULL; return(g) }
  repeat {
    x1 <- 2 * u53(1) - 1; x2 <- 2 * u53(1) - 1
    r2 <- x1 * x1 + x2 * x2
    if (r2 < 1 && r2 != 0) break
  }
  f <- sqrt(-2 * log(r2) / r2)
  cache <<- f * x1
  f * x2
}
np_normal <- function(mean, sd, n) mean + sd * vapply(seq_len(n), function(i) gauss(), 0)

u_male <- u53(N)                                        # np.random.rand(N)
Age <- trunc(pmin(pmax(np_normal(51, 5, N), 45), 60))   # np.random.normal(51, 5, N), clipped, truncated
BMI <- round(pmin(pmax(np_normal(23.2, 2, N), 20), 26), 1)
u_unknown <- u53(N)                                     # a vector of N uniforms that no published column uses
u_hyperlip <- u53(N)
u_diabetes <- u53(N)
u_chd <- u53(N)

# --- compare with the published workbook -----------------------------------------------------
# Sheet rows (Excel row numbers, header = row 1) whose published value differs from the recipe;
# these cells are not claimed (same lists as replay.py and the README, "Not explained")
not_repro <- list(
  PreLDL  = c(7, 16, 17, 19, 21, 22, 23, 30, 31, 36, 39, 46, 47, 55, 58, 63, 77, 115, 117, 120, 124, 128, 136),
  PostLDL = c(15, 16, 17, 23, 29, 31, 32, 37, 72, 233, 237, 240, 253, 259),
  MinLDL  = c(5, 7, 15, 19, 22, 23, 29, 31, 36, 37, 46, 47, 55, 105, 178, 181, 182, 183, 187, 199, 212, 218, 243,
              249, 252, 259),
  MaxLDL  = c(4, 10, 16, 24, 27, 29, 31, 37, 42, 46, 47, 50, 61, 66, 75, 78, 88, 168, 170),
  MeanLDL = c(9, 14, 15, 16, 18, 19, 23, 48, 57, 105, 125, 151))
not_repro_bin <- list(Hyperlipemia = 116)

gen <- list(Age = Age, BMI = BMI, PreLDL = round(PreLDL, 2), PostLDL = round(PostLDL, 2),
            MinLDL = round(MinLDL, 2), MaxLDL = round(MaxLDL, 2), MeanLDL = round(MeanLDL, 2))
sheet_row <- seq_len(nrow(pub)) + 1
failures <- 0; claimed <- 0
for (nm in names(gen)) {
  same <- abs(gen[[nm]][rows] - pub[[nm]]) < 1e-9
  listed <- sheet_row %in% not_repro[[nm]]
  failures <- failures + sum(same == listed)           # a claimed cell that differs, or a listed cell that matches
  claimed <- claimed + sum(same)
  cat(sprintf("%s: %d of %d cells reproduced%s\n", nm, sum(same), nrow(pub),
              if (sum(same) < nrow(pub)) sprintf(" (%d differ, listed)", nrow(pub) - sum(same)) else ""))
}

# 0/1 columns: 1 where the uniform draw exceeds a threshold, the roundest value inside the interval the
# published values allow (see README); Hyperlipemia has one cell that does not follow the pattern
bin <- list(Male = list(u_male, 0.395), Hyperlipemia = list(u_hyperlip, 0.675),
            Diabetes = list(u_diabetes, 0.8495), Coronary.heart.disease = list(u_chd, 0.95))
for (nm in names(bin)) {
  same <- as.integer(bin[[nm]][[1]][rows] > bin[[nm]][[2]]) == pub[[nm]]
  listed <- sheet_row %in% not_repro_bin[[nm]]
  failures <- failures + sum(same == listed)
  claimed <- claimed + sum(same)
  cat(sprintf("%s: %d of %d cells equal (uniform draw > %g)\n", nm, sum(same), nrow(pub), bin[[nm]][[2]]))
}
n_listed <- sum(lengths(not_repro)) + sum(lengths(not_repro_bin))
if (failures > 0) { cat(sprintf("\nFAIL: %d cells disagree with the lists above\n", failures)); quit(status = 1) }
cat(sprintf("\n%d of %d claimed cells reproduced exactly in R (Age, BMI and the 0/1 columns through NumPy's stream rebuilt by hand); %d other cells are listed as not reproduced.\n",
            claimed, claimed, n_listed))
quit(status = 0)
