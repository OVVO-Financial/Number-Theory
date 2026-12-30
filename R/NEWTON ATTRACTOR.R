### ---------------------------------------------------------------------
###  NEWTON ATTRACTOR  --  the dual-root pull on the real line
###
###  f(x) = x^2 + C   (C > 0)  has no real root.  Its two roots are the
###  conjugate pair  +/- i*sqrt(C), whose simultaneous-real pair under the
###  mapping of this repository,  a + bi -> [a - b, a + b],  is
###
###        + i*sqrt(C)  ->  [-sqrt(C), +sqrt(C)]
###        - i*sqrt(C)  ->  [+sqrt(C), -sqrt(C)]
###
###  i.e. BOTH roots carry the same unordered real pair  {-sqrt(C), +sqrt(C)}.
###  Those are the two red reference lines of the original script.
###
###  Running Newton-Raphson on the reals from a real seed shows four facts,
###  each of which the animation draws and each of which is verified in
###  Newton_attractor_checks() at the bottom of this file:
###
###   1. EQUAL PULL.  For every real x,  |x - i*sqrt(C)| = |x + i*sqrt(C)|
###      = sqrt(x^2 + C), exactly.  A real iterate is never nearer one root
###      than the other: it is pulled by the pair, simultaneously.
###   2. THE REAL LINE IS THE TIE.  Newton's method for a quadratic is
###      conjugate to w -> w^2, so the two basins of attraction are exactly
###      the two open half-planes split by the perpendicular bisector of the
###      roots -- here the real axis itself.  Every real seed sits on the
###      knife edge and therefore never converges.
###   3. THE ORBIT IS ANGLE DOUBLING.  With x = sqrt(C)*cot(theta) the Newton
###      step  x -> (x^2 - C)/(2x)  becomes exactly  theta -> 2*theta (mod pi).
###      Chaos, not failure to converge: Lyapunov exponent log 2.
###   4. THE PAIR IS THE INTERQUARTILE RANGE.  Doubling preserves Lebesgue
###      measure in theta, and |x| <= sqrt(C) is exactly theta in
###      [pi/4, 3pi/4] -- half the circle.  So the real orbit's limiting
###      distribution is Cauchy with scale sqrt(C): half of all iterates land
###      in [-sqrt(C), +sqrt(C)] and the orbit's quartiles ARE the
###      simultaneous-real pair of the imaginary roots.
###
###  Usage
###  -----
###    source("NEWTON ATTRACTOR.R")
###    Newton_attractor(25)                              # on-screen animation
###    Newton_attractor(25, gif = "../Images/Newton Attractor Dual Roots.gif")
###    Newton_attractor_checks(25)                       # numerical audit
###
###  The gif is assembled with ImageMagick ("magick" or "convert") or ffmpeg,
###  whichever is on the PATH; if none is, the png frames are kept and the
###  path to them is reported.
### ---------------------------------------------------------------------


### Newton step for f(x) = x^2 + C, using the exact derivative f'(x) = 2x.
### (The original script used a forward difference with h = 0.01, which also
### disguised the fact that x0 = 0 is the singular point of the map.)
Newton_step <- function(x, constant) (x^2 - constant) / (2 * x)

### The real orbit, plus its angle coordinate theta = atan2(sqrt(C), x),
### in which the map is exactly theta -> 2*theta (mod pi).
Newton_orbit <- function(constant, x0 = 0.7, N = 90) {
  if (constant <= 0) stop("constant must be > 0 so that the roots are imaginary")
  s <- sqrt(constant)
  if (x0 == 0) {
    x0 <- 0.7
    message("x0 = 0 is the pole of the Newton map (f'(0) = 0); using x0 = 0.7")
  }
  x <- numeric(N + 1)
  x[1] <- x0
  for (i in seq_len(N)) {
    nxt <- Newton_step(x[i], constant)
    if (!is.finite(nxt)) { x <- x[seq_len(i)]; break }
    x[i + 1] <- nxt
  }
  list(x = x, theta = atan2(s, x), s = s, constant = constant)
}


### Compact number formatting (formatC pads to `digits`, which looks like a bug
### in a plot title).
nf <- function(v, d = 7) formatC(v, format = "g", digits = d, width = 1)


### ---------------------------------------------------------------------
###  style = "pairs" (default): the original two-panel phase plot.
###
###  Consecutive estimates are plotted against each other and the trace is
###  never cleared, so what accumulates is the cumulative pull: the steelblue
###  path keeps being drawn back across the two red root lines at +/- sqrt(C),
###  densely in "Zoom" and with the rare long excursions in "Total".  The path
###  crosses X0 = 0 exactly on those lines, since (x^2 - C)/(2x) = 0 if and
###  only if x = +/- sqrt(C).
### ---------------------------------------------------------------------
Newton_attractor_frame_pairs <- function(orb, k) {

  x <- orb$x; s <- orb$s; C <- orb$constant
  np <- length(x) - 1                    # number of consecutive pairs
  k  <- max(1, min(k, np))

  ## A long run is Cauchy-tailed, so the literal full range puts the two root
  ## lines on top of each other at the origin.  `clip` windows "Total" on a
  ## quantile of |x| instead, and the panel says how many iterates it leaves
  ## outside; clip = 1 restores the literal range.
  clip  <- if (is.null(orb$clip))  0.90 else orb$clip
  W     <- if (clip >= 1) max(abs(x)) else unname(quantile(abs(x), clip))
  out   <- sum(abs(x[seq_len(k + 1)]) > W)
  ## With many iterations the trace is read as density, not as a single path.
  alpha <- if (is.null(orb$alpha)) max(0.22, min(1, 80 / np)) else orb$alpha
  lwd   <- if (np > 300) 0.9 else 1.5
  trace <- adjustcolor("steelblue", alpha.f = alpha)

  par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2.6, 1.2), oma = c(2.4, 0, 4.0, 0),
      bg = "white", cex.main = 1.15, cex.lab = 0.95, cex.axis = 0.85)

  ## ---- Total: the whole excursion range ------------------------------
  plot(x[1:k], x[2:(k + 1)], type = "l", col = trace, lwd = lwd,
       main = "Total", xlab = "X1", ylab = "X0",
       xlim = c(-W, W), ylim = c(-W, W))
  abline(v = c(-s, s), col = "red", lwd = 1.6)
  points(x[k], x[k + 1], pch = 16, col = "steelblue4", cex = 1.2)
  if (clip < 1)
    mtext(sprintf("window holds %.0f%% of the orbit; %d excursion%s beyond \u00b1%s",
                  100 * clip, out, if (out == 1) "" else "s", nf(W, 4)),
          side = 3, line = 0.15, cex = 0.7, col = "#777777")

  ## ---- Zoom: the crowding between the two roots ----------------------
  plot(x[1:k], x[2:(k + 1)], type = "l", col = trace, lwd = lwd,
       main = "Zoom", xlab = "X1", ylab = "X0",
       xlim = c(-2 * s, 2 * s), ylim = c(-2 * s, 2 * s))
  abline(v = c(-s, s), col = "red", lwd = 1.6)
  points(x[k], x[k + 1], pch = 16, col = "steelblue4", cex = 1.2)

  inside <- mean(abs(x[seq_len(k + 1)]) <= s)
  mtext(sprintf("Newton-Raphson on f(x) = x\u00b2 + %s : the cumulative pull of the dual roots",
                nf(C, 8)),
        outer = TRUE, line = 2.0, cex = 1.3, font = 2)
  mtext(sprintf("roots \u00b1i\u221a%s = \u00b1%si   \u2192   simultaneous reals  [ %s , %s ]   (red)",
                nf(C, 8), nf(s), nf(-s), nf(s)),
        outer = TRUE, line = 0.8, cex = 0.95, col = "red")
  mtext(sprintf("iteration %d of %d        inside [ -\u221aC , +\u221aC ] so far: %.0f%%   (limit 50%%)",
                k, np, 100 * inside),
        side = 1, outer = TRUE, line = 0.9, cex = 0.85, col = "#555555")
}


### ---------------------------------------------------------------------
###  style = "analysis": four panels, one per claim, driven by iterate `k`.
### ---------------------------------------------------------------------
Newton_attractor_frame <- function(orb, k) {

  x <- orb$x; s <- orb$s; C <- orb$constant
  n <- length(x)
  xk <- x[k]
  u  <- x / s                                  # orbit in units of sqrt(C)
  tt <- orb$theta / pi                         # angle coordinate in units of pi

  col_up   <- "#1f6fb4"   # basin of  +i*sqrt(C)
  col_dn   <- "#c0392b"   # basin of  -i*sqrt(C)
  col_pair <- "#188f4d"   # the simultaneous-real pair
  col_orb  <- "#2b2b2b"

  par(mfrow = c(2, 2), mar = c(4.1, 4.8, 3.1, 1.1),
      oma = c(3.2, 0, 3.4, 0), bg = "#fbfbf9",
      cex.main = 1.12, cex.lab = 0.95, cex.axis = 0.85)

  ## ---- Panel 1: the two roots pulling a real iterate, equally -------
  ## The window steps through discrete zoom levels rather than tracking the
  ## iterate continuously: the orbit can fly a long way out, but a window that
  ## rescaled every frame would redraw the whole panel every frame (and triple
  ## the size of the gif).
  W <- 2.5 * s * 2^max(0, ceiling(log2(max(1, 1.15 * abs(xk) / (2.5 * s)))))
  plot(NA, xlim = c(-W, W), ylim = c(-W, W), asp = 1,
       xlab = "Real", ylab = "Imaginary",
       main = "1. Both roots pull every real point equally")
  usr <- par("usr")
  rect(usr[1], 0, usr[2], usr[4], col = "#e8f1f9", border = NA)   # upper basin
  rect(usr[1], usr[3], usr[2], 0, col = "#faeae8", border = NA)   # lower basin
  text(usr[1] + 0.03 * (usr[2] - usr[1]), usr[4] * 0.88,
       "basin of  +i\u221aC", col = col_up, adj = 0, cex = 0.8)
  text(usr[1] + 0.03 * (usr[2] - usr[1]), usr[3] * 0.88,
       "basin of  -i\u221aC", col = col_dn, adj = 0, cex = 0.8)

  ## the real axis is the exact boundary between the two basins
  abline(h = 0, col = col_orb, lwd = 2.4)
  wide <- W > 4 * s            # zoomed far out: drop the crowded annotation
  if (!wide) {
    tie_x <- if (xk > 0) usr[1] + 0.02 * (usr[2] - usr[1])
             else        usr[2] - 0.02 * (usr[2] - usr[1])
    text(tie_x, 0.012 * W, "real axis = the exact tie",
         adj = c(if (xk > 0) 0 else 1, 0), cex = 0.78, col = col_orb)
  }

  ## both roots lie on one circle centred on the iterate: the equal pull
  d <- sqrt(xk^2 + C)
  ang <- seq(0, 2 * pi, length.out = 361)
  lines(xk + d * cos(ang), d * sin(ang), col = "#9aa0a6", lty = 2)

  ## the simultaneous-real pair of the roots, marked below the axis
  segments(c(-s, s), -0.05 * W, c(-s, s), 0.05 * W, col = col_pair, lwd = 2.4)
  segments(-s, -0.075 * W, s, -0.075 * W, col = col_pair, lwd = 1.3, lty = 3)
  if (!wide)
    text(-s, -0.075 * W, "[ -\u221aC , +\u221aC ]  ", col = col_pair,
         cex = 0.85, adj = c(1, 0.5))

  ## the two tethers -- the pull itself
  arrows(xk, 0, 0,  s, col = col_up, lwd = 3.2, length = 0.09)
  arrows(xk, 0, 0, -s, col = col_dn, lwd = 3.2, length = 0.09)
  points(x[seq_len(k)], rep(0, k), pch = 16, cex = 0.55, col = "#9a9a9a")
  points(xk, 0, pch = 21, bg = "#f2c200", col = col_orb, cex = 1.7, lwd = 1.6)
  points(c(0, 0), c(s, -s), pch = 21, bg = c(col_up, col_dn),
         col = "white", cex = 2.1, lwd = 1.8)
  if (!wide) {
    text(0,  s, "  +i\u221aC", adj = c(0, 0.2), col = col_up, cex = 0.9, font = 2)
    text(0, -s, "  -i\u221aC", adj = c(0, 0.8), col = col_dn, cex = 0.9, font = 2)
  }

  legend("bottomright", bty = "n", cex = 0.78, text.col = col_orb,
         legend = c(sprintf("x%d = %s", k - 1, nf(xk)),
                    sprintf("|x - i\u221aC| = |x + i\u221aC| = %s", nf(d)),
                    "pull imbalance = 0, exactly"))

  ## ---- Panel 2: the same step as angle doubling ----------------------
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i",
       xlab = expression(theta / pi), ylab = expression(2 * theta / pi ~ (mod ~ 1)),
       main = "2. The Newton step is exactly angle doubling")
  rect(0.25, 0, 0.75, 1, col = "#eaf6ee", border = NA)
  abline(v = c(0.25, 0.75), col = col_pair, lwd = 1.8)
  text(c(0.25, 0.75), 0.025, c(" x = +\u221aC", " x = -\u221aC"),
       col = col_pair, cex = 0.72, adj = 0)
  segments(0, 0, 0.5, 1, col = col_orb, lwd = 2)
  segments(0.5, 0, 1, 1, col = col_orb, lwd = 2)
  abline(0, 1, col = "#999999", lty = 2)
  if (k >= 2) {
    j <- max(1, k - 6):k                        # a short cobweb tail
    for (m in head(j, -1)) {
      segments(tt[m], tt[m], tt[m], tt[m + 1], col = "#f2c200", lwd = 1.7)
      segments(tt[m], tt[m + 1], tt[m + 1], tt[m + 1], col = "#f2c200", lwd = 1.7)
    }
  }
  points(tt[k], tt[k], pch = 21, bg = "#f2c200", col = col_orb, cex = 1.5)
  legend("topleft", bty = "n", cex = 0.76, inset = c(-0.02, 0),
         legend = c(expression(x == sqrt(C) * ~ cot(theta)),
                    expression(theta[n + 1] == 2 * theta[n] ~ (mod ~ pi))))
  mtext("green band  |x| \u2264 \u221aC  is exactly half the circle",
        side = 3, line = 0.15, cex = 0.68, col = col_pair)

  ## ---- Panel 3: the orbit never converges ---------------------------
  rng <- max(3, max(abs(asinh(u[seq_len(min(n, length(u)))]))))
  plot(NA, xlim = c(0, n - 1), ylim = c(-rng, rng), yaxt = "n",
       xlab = "Newton iteration", ylab = expression(x[n] / sqrt(C)),
       main = "3. No convergence, but it keeps returning")
  tick <- c(-30, -10, -3, -1, 0, 1, 3, 10, 30)
  tick <- tick[abs(asinh(tick)) <= rng]
  axis(2, at = asinh(tick), labels = tick, las = 1)
  rect(-1, asinh(-1), n + 1, asinh(1), col = "#eaf6ee", border = NA)
  abline(h = asinh(c(-1, 1)), col = col_pair, lwd = 1.8)
  abline(h = 0, col = "#cccccc", lty = 3)
  lines(0:(k - 1), asinh(u[seq_len(k)]), col = col_orb, lwd = 1.3)
  points(0:(k - 1), asinh(u[seq_len(k)]), pch = 16, cex = 0.5, col = col_orb)
  points(k - 1, asinh(u[k]), pch = 21, bg = "#f2c200", col = col_orb, cex = 1.5)
  text(n - 1, asinh(1), "\u00b1\u221aC ", col = col_pair, cex = 0.75,
       adj = c(1, -0.4))

  ## ---- Panel 4: the pair is the interquartile range ------------------
  bw <- 0.5
  bk <- seq(-6, 6, by = bw)
  uu <- u[seq_len(k)]
  ins <- uu[uu >= -6 & uu <= 6]
  h <- hist(ins, breaks = bk, plot = FALSE)
  dens <- pmin(h$counts / (k * bw), 0.5)        # normalised by ALL iterates
  plot(NA, xlim = c(-6, 6), ylim = c(0, 0.5),
       xlab = expression(x[n] / sqrt(C)), ylab = "density",
       main = "4. The pair is the orbit's interquartile range")
  rect(h$breaks[-length(h$breaks)], 0, h$breaks[-1], dens,
       col = "#dfe6ee", border = "#b9c4d0")
  g <- seq(-6, 6, length.out = 400)
  lines(g, 1 / (pi * (1 + g^2)), col = col_orb, lwd = 2)
  abline(v = c(-1, 1), col = col_pair, lwd = 2)
  frac <- mean(abs(uu) <= 1)
  legend("topright", bty = "n", cex = 0.78,
         legend = c("Cauchy(0, \u221aC)  limit law",
                    sprintf("in [-\u221aC, +\u221aC]: %d/%d = %.0f%%",
                            sum(abs(uu) <= 1), k, 100 * frac),
                    "exact limit: 50%"),
         lty = c(1, NA, NA), lwd = c(2, NA, NA),
         col = c(col_orb, NA, NA))

  ## ---- titles --------------------------------------------------------
  mtext(sprintf("Newton-Raphson on f(x) = x\u00b2 + %s : the pull of the dual roots",
                nf(C, 8)),
        outer = TRUE, line = 1.3, cex = 1.3, font = 2)
  mtext(sprintf("roots \u00b1i\u221a%s = \u00b1%si    \u2192    simultaneous reals  [ %s , %s ]",
                nf(C, 8), nf(s), nf(-s), nf(s)),
        outer = TRUE, line = 0.1, cex = 0.92, col = col_pair)
  mtext("a + bi \u2192 [a - b, a + b] : both imaginary roots share the one real pair, and the real orbit is governed by it",
        side = 1, outer = TRUE, line = 1.4, cex = 0.8, col = "#555555")
}


### ---------------------------------------------------------------------
###  Driver: on-screen animation, or a gif.
### ---------------------------------------------------------------------
### `frames` caps the number of drawn frames: a long run is animated one
### iteration at a time at the start and then in accelerating blocks, so the gif
### stays a reasonable length whatever N is.
Newton_attractor <- function(constant = 25, x0 = 0.7, N = 1000, gif = NULL,
                             style = c("pairs", "analysis"),
                             frames = 170, clip = 0.90, alpha = NULL,
                             width = NULL, height = NULL, res = 96,
                             delay = 10, hold = 24, colors = 64, fuzz = 2,
                             pause = 0.05) {

  style <- match.arg(style)
  draw  <- if (style == "pairs") Newton_attractor_frame_pairs
           else                  Newton_attractor_frame
  if (is.null(width))  width  <- if (style == "pairs") 1000 else 900
  if (is.null(height)) height <- if (style == "pairs")  560 else 900

  orb <- Newton_orbit(constant, x0 = x0, N = N)
  orb$clip <- clip; orb$alpha <- alpha
  n   <- if (style == "pairs") length(orb$x) - 1 else length(orb$x)

  ## one frame per iteration while there is something to see in each, then
  ## geometrically spaced blocks
  ks <- if (n <= frames) seq_len(n) else {
    head_n <- min(30, frames %/% 4)
    unique(c(seq_len(head_n),
             round(exp(seq(log(head_n + 1), log(n),
                           length.out = frames - head_n)))))
  }

  if (is.null(gif)) {                                  # interactive preview
    for (k in ks) {
      draw(orb, k)
      Sys.sleep(pause)
    }
    return(invisible(orb))
  }

  dir.create(dirname(gif), showWarnings = FALSE, recursive = TRUE)
  frame_dir <- file.path(tempdir(), "newton_attractor_frames")
  unlink(frame_dir, recursive = TRUE); dir.create(frame_dir, recursive = TRUE)

  for (i in seq_along(ks)) {
    png(file.path(frame_dir, sprintf("frame_%04d.png", i)),
        width = width, height = height, res = res, type = "cairo")
    draw(orb, ks[i])
    dev.off()
  }
  ## hold the last frame so the gif pauses on the finished picture
  nf_drawn <- length(ks)
  last <- file.path(frame_dir, sprintf("frame_%04d.png", nf_drawn))
  for (k in seq_len(hold))
    file.copy(last, file.path(frame_dir, sprintf("frame_%04d.png", nf_drawn + k)))

  paths <- file.path(frame_dir,
                     sprintf("frame_%04d.png", seq_len(nf_drawn + hold)))
  ok <- Newton_assemble_gif(paths, gif, delay, colors, fuzz)
  if (ok) {
    message(sprintf("wrote %s  (%d iterations in %d frames, %.1f MB)",
                    gif, n, nf_drawn + hold,
                    file.info(gif)$size / 1024^2))
  } else {
    message("no gif encoder found on the PATH (magick / convert / ffmpeg); ",
            "frames kept in ", frame_dir)
  }
  invisible(orb)
}


### Assemble the frames with whatever encoder is available.  ImageMagick is
### preferred: it palette-reduces and frame-differences, which ffmpeg's plain
### gif muxer does not, and the difference is an order of magnitude in size.
### (Frame names are passed as arguments, not as an "@list" file, because the
### default IM6 security policy forbids indirect reads.)
Newton_assemble_gif <- function(frames, gif, delay = 12, colors = 64,
                                fuzz = 2) {
  for (bin in c("magick", "convert")) {
    if (nzchar(Sys.which(bin))) {
      args <- c(if (bin == "magick") "convert", "-delay", delay, "-loop", "0",
                shQuote(frames), "-colors", colors,
                "-fuzz", paste0(fuzz, "%"),
                "-layers", "OptimizeFrame", "-layers", "OptimizeTransparency",
                shQuote(gif))
      if (system2(bin, args) == 0 && file.exists(gif)) return(TRUE)
    }
  }
  if (nzchar(Sys.which("ffmpeg"))) {
    pat <- file.path(dirname(frames[1]), "frame_%04d.png")
    if (system2("ffmpeg", c("-y", "-framerate", round(100 / delay),
                            "-i", shQuote(pat), shQuote(gif))) == 0) return(TRUE)
  }
  FALSE
}


### ---------------------------------------------------------------------
###  Numerical audit of the four claims the animation makes.
### ---------------------------------------------------------------------
Newton_attractor_checks <- function(constant = 25, N = 2e5) {
  s <- sqrt(constant)
  cat("f(x) = x^2 +", constant, " roots:", format(polyroot(c(constant, 0, 1))), "\n")
  cat("simultaneous-real pair of +i*sqrt(C): [",
      -s, ",", s, "]\n\n")

  xs <- c(-17.3, -1, 0.004, 2.5, 88)
  d_plus  <- Mod(xs - complex(real = 0, imaginary =  s))
  d_minus <- Mod(xs - complex(real = 0, imaginary = -s))
  cat("1. equal pull, max |d+ - d-| over test points:",
      max(abs(d_plus - d_minus)),
      " max |d+ - sqrt(x^2+C)|:", max(abs(d_plus - sqrt(xs^2 + constant))), "\n")

  set.seed(1)
  z0 <- complex(real = runif(2000, -8 * s, 8 * s),
                imaginary = runif(2000, -8 * s, 8 * s))
  z0[Im(z0) == 0] <- z0[Im(z0) == 0] + complex(imaginary = 1e-9)
  z <- z0
  for (k in 1:200) z <- z - (z^2 + constant) / (2 * z)
  cat("2. complex seeds converging to the root on their own side of the",
      "real axis:", sum(sign(Im(z)) == sign(Im(z0))), "/", length(z0), "\n")

  th <- c(0.1, 0.37, 1, 2.2, 2.9)
  cat("3. max |Newton(sqrt(C)cot t) - sqrt(C)cot(2t)| :",
      max(abs(Newton_step(s / tan(th), constant) - s / tan(2 * th))), "\n")

  o <- Newton_orbit(constant, x0 = 0.7, N = N)$x[-1]
  cat("4. fraction of", length(o), "iterates in [-sqrt(C), sqrt(C)] :",
      mean(abs(o) <= s), " (exact limit 0.5)\n")
  cat("   empirical quartiles / sqrt(C) :",
      format(quantile(o, c(0.25, 0.5, 0.75)) / s, digits = 4),
      " (exact -1, 0, 1)\n")

  ## 5. what a long run is, and is not.  Doubling has Lyapunov exponent log 2,
  ## so two seeds a double's worth apart separate in roughly 53/log2(e) steps
  ## and no trajectory survives 1000 iterations in double precision.  The
  ## statistics do: they belong to the map, not to the trajectory.
  a <- Newton_orbit(constant, x0 = 0.7,         N = 200)$x
  b <- Newton_orbit(constant, x0 = 0.7 + 1e-12, N = 200)$x
  m <- min(length(a), length(b))
  split_at <- which(abs(a[seq_len(m)] - b[seq_len(m)]) > s)[1]
  cat("5. seeds 1e-12 apart part company (by more than sqrt(C)) at step",
      split_at, "\n")
  cat("   but over", length(o), "steps both seeds agree on the statistics:",
      format(mean(abs(o) <= s), digits = 4), "vs",
      format(mean(abs(Newton_orbit(constant, 0.7 + 1e-12, N)$x[-1]) <= s),
             digits = 4), "\n")
  invisible(NULL)
}

### Note on arithmetic: the orbit is conjugate to doubling, so its Lyapunov
### exponent is log 2 and a double-precision trajectory shadows the exact one
### rather than reproducing it. Every statement above is a property of the map,
### not of one trajectory: the equal-pull identity and the conjugacy are exact,
### and the quartile result is a statement about the invariant measure, which
### Newton_attractor_checks() reproduces to two decimal places over 2e5 steps.
