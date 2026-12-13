# How far the first opposite sign can lie in a Salem return

Normalize a nonzero signed return by removing its initial zeros and choosing its sign so that its constant coefficient is one. Say it has no opposite sign in its first $b$ sites if all coefficients at exponents $0,\ldots,b-1$ are zero or one. When needed extend the word by zeros. Let $B_*(\alpha)$ be the supremum of the positive integers $b$ attainable at the multiplier $\alpha$, with value zero if there is no such return.

For every Salem number $\beta>1$ of log Mahler measure $H=\ln\beta$,
$$
 B_*(\beta)=\left\lceil
      \frac{\ln(1/(1-e^{-H}))}{H}\right\rceil-1 .                    \tag{1}
$$
The same maximum holds if the signed relation must have no proper nonempty vanishing subsum. It also holds, separately, when its first $b$ sites must consist of one consecutive run of ones followed by zeros and every later $b$-site interval must be a sum of at most three constant-sign runs. In this latter statement one can require the corresponding run condition at the opposite end too, using its own endpoint sign. Degree, arity, and width are unrestricted. The strict cutoff includes the case where the real expression in (1) is an integer.

## A binary code and its exact exponential rate

Write $Y_n(x)$ for the number of sums of the first $n$ powers of $x$ with binary digits. For an integer $b\ge1$, define $0<\rho_b<1$ by $\rho_b^b=1-\rho_b$, and let $\lambda_b=1/\rho_b$. Consider the binary words of length $n$ which start in zero and in which every maximal constant run has length at least $b$. They correspond to compositions of $n$ into parts at least $b$. With the empty composition included their counting series is
$$
         \frac{1-z}{1-z-z^b}.
$$
For $n\ge b$ their count is at least $\lambda_b^{n-2b+1}$. Indeed the single constant word suffices at widths $b,\ldots,2b-1$, and the coefficient recursion then gives the bound by induction. Appending $b$ zeros gives a family with both end symbols fixed, of size at least $\lambda_b^{n-3b+1}$ at every width $n\ge 2b$.

At the first disagreement of two words in this family exactly one changes its symbol. That word keeps its new symbol for at least $b$ sites. The other can match it after a single change and then cannot change back within the same window. The difference, oriented to start with one, therefore has one run of ones followed by zeros through site $b$. The argument also works from the other end. Any interval of $b$ sites has at most one internal change in each word, so their difference there is a sum of at most three signed constant runs. These assertions apply to the whole difference, including after trimming the common ends.

Consequently at an arbitrary nonzero field multiplier, including a multiplier modulo a prime, the entirely observed inequality
$$
                Y_n(x)<\lambda_b^{n-3b+1},\qquad n\ge2b,                \tag{2}
$$
forces a signed return with all the indicated run constraints. There is no order assumption. At an algebraic unit of log Mahler measure $H$, the point count in the fixed Minkowski lattice gives $Y_n(\alpha)\le C_\alpha(n+1)^d e^{nH}$. Indeed each embedding has radius at most $n\max(1,|\sigma\alpha|)^{n-1}$, and a bounded fundamental cell thickens these radii by only a fixed constant. Thus $\ln\lambda_b>H$ forces such a return. Under this strict inequality there are, in fact, at least $\exp[(\ln\lambda_b-H-o(1))n]$ different normalized returns through width $n$ with these run constraints. For a family of size $J$, there are at least $J^2/Y_n-J$ ordered collisions between different words, at most $J$ per signed difference and at most $2n$ differences per normalized return.

The code has the greatest possible exponential rate for the weaker requirement that each pairwise difference has any same-sign head on the $b$ sites starting at its first disagreement. To see this, evaluate every binary word at the real number $\rho_b$. If the first disagreement is at site $i$ with $i+b\le n$, the absolute gap is at least
$$
          \rho_b^i-\sum_{j=i+b}^{n-1}\rho_b^j
          =\rho_b^n/(1-\rho_b).
$$
If $i+b>n$, the gap is at least $\rho_b^i$. All values lie in $[0,1/(1-\rho_b)]$ and their gaps are at least $\rho_b^n$. Every such family therefore has size at most $1+\lambda_b^n/(1-\rho_b)$. This optimality concerns families chosen by the pairwise sign constraint. The earlier highest-disagreement problem instead counts families with a bound on the number of differing sites in that window. [Highest-disagreement families](how-many-binary-words-can-certify-a-gap-at-the-highest-disagreement.md)

## The obstruction at a single irreducible factor

Whenever a unit has a positive real conjugate $\eta\in(0,1)$, a signed return with no opposite sign in the first $b$ sites has head value at least one there. Its remaining digits have total absolute value strictly less than $\eta^b/(1-\eta)$ because the word is finite. It follows that
$$
               b<\frac{\ln(1/(1-\eta))}{-\ln\eta}.                     \tag{3}
$$
Every multiple and every translate after normalization obeys this restriction. At a Salem source $\eta=\beta^{-1}=e^{-H}$, inequality (3) is exactly $H<\ln\lambda_b$, which was sufficient in the preceding construction. To get an indecomposable return, partition the terms of a return into inclusion-minimal vanishing subsums and retain the part containing the constant term. Its first $b$ sites are still nonnegative. The stronger run constraint and indecomposability in (1) are separate conclusions. Equally, (1) applies to a nontorsion unit whenever $e^{-H}$ is a positive real conjugate.

More generally, if the first $b$ sites form one normalized signed geometric progression block of rank at most $r$ as in the [progression-block gap](a-single-factor-gap-from-signed-progression-blocks-at-one-end.md), each ordinary or alternating geometric sum in the defining product has value at least $1-\eta$ at $\eta$. Thus (3) holds with its right side multiplied by $r+1$, even if all later coefficients are unrestricted signed digits. On a hypothetical Salem sequence $H\to0$, (1) is asymptotic to $\ln(1/H)/H$. This is $o(d)$ by Dobrowolski. Unconditionally, already the irreducible Coxeter Salem units of unbounded degree approaching the plastic number have bounded $B_*$, and bounded possible head length at each fixed rank. This rules out forcing degree-sized such heads by selecting among all signed multiples. [Coxeter family](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#divergence-on-a-set-of-primes-of-density-one)

For a full radical $\gamma^m=\beta$ with $[\mathbb Q(\gamma):\mathbb Q(\beta)]=m$ of a Salem unit $\beta<2$, the exact first-opposite-sign maximum is $m B_*(\beta)$. The powers in the $m$ exponent classes belong to independent lanes. The lane containing the initial digit is itself a normalized return at $\beta$ and must encounter a negative digit by exponent $B_*(\beta)$ in that lane. Conversely dilation of an attaining return realizes the bound, also in the indecomposable class. This scaling concerns the unrestricted same-sign head.

Finally fix any one of these Salem sources with $H<\ln 2$, or a fixed full radical thereof. At every sufficiently large degree-one reducing prime, the same respective maximum is observed using returns only through the physical width $n=\lceil\log_2p\rceil$. All native witnessing words eventually fit. A nonzero signed value through this width has integer norm of size at most $n^{\deg\gamma}\exp((n-1)H)<p$ for the fixed full radical, with the analogous estimate at the seed. Thus no additional signed zeros appear anywhere in the tested window. The width restriction matters: on the full infinite prime list, $1-T^{k\,\mathrm{ord}(x)}$ delays every opposite sign arbitrarily long.
