# MTH1065-1077-Group-Assignment
MTH1065/1077 Group Assignment - Up-and-out put - Eoghan Scanlan and Emma Hopkins
Group number = 6 -> a = 8 -> exponent = 2


CLAUDE SUGGESTIONS:
Needed changes

(a) Add a comment saying the S update uses the simplified Milstein scheme. The cross term from the S noise coefficient depending on V involves a double integral of the two Brownian motions that can't be simulated from the increments, so it's dropped.
(a) Extend the truncation comment: it's only a safeguard. The ξV² noise vanishes as V approaches 0 while the drift κ(θ − V) pushes V up, so V doesn't go negative in practice.
(b)(i) Replace "higher prevalence of results = 0" with the strengthened comment: noise at small M, discretisation error at small N, and Euler and Milstein agreeing because they have the same weak order.
(c)(i) Replace both comments with the strengthened version: the payoff can never exceed the vanilla payoff, up-and-out + up-and-in = vanilla, and the paths that lose out hit 130 and then end below 110.
(c)(iii) Explain the pattern. The barrier is only checked at grid points, so crossings between steps are missed. That gives fewer knock-outs and an upward bias at small N, which shrinks as N grows.
(d)(iii) Explain why b* changes sign (≈ −0.16 in (d)(i), ≈ +0.36 here). Pair-averaging cancels the linear up/down part of S_T, and what's left reflects the size of the moves, which the pair-averaged put payoff also rises with.
Submission: coversheet at the front, with the theory and outputs in one PDF, and the .R file submitted separately.

Theory for the PDF

Setup

Group number 6, so a = 8 and dV = κ(θ − V)dt + ξV² dW^V.

(a)

Correlated Brownian motions: W^S = ρW^V + √(1−ρ²)W^⊥, discretised as ΔW = √h·Z, with Var(ΔW) = h.
The Euler scheme written out for V and S.
The general Milstein form: X_{n+1} = X_n + a·h + b·ΔW + ½·b·b′·(ΔW² − h).
The Milstein correction for V: b = ξV², b′ = 2ξV, giving ξ²V³(ΔW² − h).
The Milstein correction for S: b = √V·S, ∂b/∂S = √V, giving ½VS(ΔW² − h).
Adjustments: truncation of V inside √V (and why V stays non-negative), and the dropped cross term (simplified Milstein).
Convergence orders: Euler has strong order 0.5 and weak order 1; Milstein has strong order 1 and weak order 1.

(b)(i)

The Monte Carlo estimator: P̂ = e^(−rT)·(1/M)·Σ(K − S_T^(m))⁺.
The error sources: statistical error of order 1/√M, plus discretisation error depending on N.

(b)(ii)

Why √V_t = √θ turns the model into geometric Brownian motion (Black–Scholes).
The Black–Scholes put formula with σ = √θ. Optionally, derive it from the call formula via put–call parity.
The hand calculation: d₁ ≈ 0.404, d₂ ≈ 0.058, price ≈ 10.70.

(c)(i)

The up-and-out payoff with the indicator 1{M_T < B_U}.
M_T approximated by the maximum over the simulated grid points.
In–out parity: up-and-out + up-and-in = vanilla.

(c)(ii)

SE = s/√M and CI = P̂ ± 1.96·SE.
The central limit theorem as the reason the interval is "asymptotic".

(c)(iii)

Discrete monitoring bias: the discrete maximum is at most the continuous maximum, which gives an upward bias that shrinks roughly like √h.
Optional: the Broadie–Glasserman continuity correction as a known fix.

(d)(i)

The control-variate estimator: Y − b(S_T − E[S_T]).
E[S_T] = S₀e^(rT), because the discounted stock price is a martingale under the risk-neutral measure.
The optimal coefficient b* = Cov(Y, S_T)/Var(S_T), giving minimum variance Var(Y)(1 − ρ²).
Why a pilot run is used: estimating b* on the same sample would introduce bias.

(d)(ii)

VRF = Var(plain)/Var(control variate).
Interpretation: VRF = k means plain Monte Carlo needs k times as many paths for the same precision.

(d)(iii)

Antithetic validity: −Z has the same distribution as Z.
The variance of a pair average: Var((Y + Y′)/2) = (σ²/2)(1 + corr(Y, Y′)). It helps when the payoff is monotone in the shocks, which makes the correlation negative.
The combined estimator: control variate applied to the pair averages.
The SE uses √(M/2), because only the pairs are independent.