# The time for repeated binary subset sums to cover the prime cycle

Let \(n=\lceil\log_2 p\rceil\), let \(m=m(n)\ge2\) satisfy \(m\ln(2n)=o(n)\), and let \(y\in\mathbb F_p^\times\) have order greater than \(2m^2\). Suppose \(W\) is a signed polynomial of degree at most \(m\), with leading coefficient one, constant term a sign and \(W(y)=0\). The polynomial and the multiplier can change with the prime. Write \(r\) for the multiplicity of \(y\) in \(W\bmod p\). Let \(F=W^{[r-1]}\) be the Hasse derivative, with \(T^i\) replaced by \(\binom i{r-1}T^{i-r+1}\) when \(i\ge r-1\), and put \(k=\max(1,\lfloor\|F\|_1/2\rfloor)\).

Write \(S_j(y)\) for the ordinary binary subset sums on the first \(j\) powers and \(D_j\) for the values on those sites with digits in \([-k,k]\cap\mathbb Z\). This is a translate of the sum of \(2k\) copies of \(S_j(y)\). In particular a simple root of a relation with \(w\) occupied sites uses at most \(w\) copies. Let \(T\) be the least \(j\) for which \(D_j=\mathbb F_p\).

For every sufficiently large prime there is exactly one monic irreducible factor \(P\mid W\) with \(P(y)=0\bmod p\). It is a nontorsion unit polynomial. Write \(H=\ln M(P)>0\). With an absolute error constant, at every such prime,
\[
 \begin{split}
       HT &=\ln p+O(m\ln(2n)),\\
       \ln |D_j|&=\min(jH,\ln p)+O(m\ln(2n))\qquad(j\ge0).
 \end{split}                                                        \tag{1}
\]
The bound is simultaneous in the width, prime, relation and multiplicity. The error in \(\ln p/T\) as an estimate of \(H\) is relative \(O(m\ln(2n)/n)\), including for varying positive measures approaching zero.

## The factor at the measured root

Let \(G\) be the product of the distinct monic irreducible factors of \(W\). The Vandermonde form of its discriminant and Hadamard's inequality give \(|\operatorname{disc}G|\le D^D M(G)^{2D-2}\), where \(D=\deg G\ge1\). The circle two-norm gives \(M(G)\le M(W)\le\sqrt{m+1}\), so \(\ln|\operatorname{disc}G|=O(m\ln(2m))<\ln p\). Distinct factors have disjoint reductions at their roots and each reduction is separable. The unique marked factor \(P\) consequently occurs to exactly exponent \(r\) in \(W\). If \(d=\deg P\), then \(rd\le m\). A cyclotomic factor would give a multiplier of order at most \(2d^2\), by \(q\le2\varphi(q)^2\). The leading and constant terms make the remaining factor a unit polynomial.

The polynomial \(F\) has a simple zero both at a complex root of \(P\) and at \(y\bmod p\). Indeed in the expansion in powers of the local variable at the root, the first nonzero coefficient of \(W\) is at exponent \(r\), and the linear coefficient after taking the Hasse derivative is \(r\) times that coefficient. Here \(p>m\). Thus \(F=AP\) with \(A\in\mathbb Z[T]\) and \(A(y)\ne0\). With \(L=\deg F\le m\), \(B=\|F\|_1\le(m+1)^r\), and \(k+1-B/2\ge1/2\), we have
\[
     d\ln(2dBL)+d\ln(2k+2)+LH\ll m\ln(2m).
                                                                    \tag{2}
\]

## Covering and counting uniformly in the source

For \(u\ge1\) put \(V_u=\prod_{P(z)=0}(1+|z|+\cdots+|z|^{u-1})\), with both members of each complex pair included. Then
\[
          e^{(u-1)H}\le V_u\le u^d e^{(u-1)H}.
\]
The covering bound from the short-recurrence theorem gives \(D_j=\mathbb F_p\) for \(j\ge L\) as soon as
\[
       (k+1-B/2)^d e^H V_j>p(dB)^d V_L .
\]
That theorem is stated with monic \(F\). Its proof applies with any integral multiple \(F=AP\) of degree \(L\) with \(A(y)\ne0\). In its interpolation step \(F(T)/((T-z)P'(z))\) evaluates, after division by \(A\), to the same Lagrange basis element, with every coefficient bound using \(B\). In the rounding step \(AB_0-FC_0\) is integral for every integral \(B_0,C_0\), and again the rounding error costs \(B/2\). The trace-dual and transference estimates use only the monic polynomial \(P\). Thus the displayed bound also covers the derivative above. [Short-recurrence covering bound and proof](../../solved-conjectures/research/lehmer-mahler-measure/how-a-short-recurrence-controls-coverage-at-each-reduction.md) · [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

It now suffices that \((j-L+1)H>\ln p+d\ln(2dBL)\). Rounding up with one spare site proves \(TH\le\ln p+O(m\ln(2m))\) by (2). In particular \(T\ll n m\) because a nontorsion unit of degree \(d\) has \(H\gg1/d\). This last weak use of a degree bound also follows from Dobrowolski's theorem. [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

For the opposite inequality count the distinct native words in the product of intervals or complex disks of radii \(k(1+|z|+\cdots+|z|^{j-1})\). Scale each coordinate by the inverse of its parenthesized sum. Two distinct native values have scaled sup distance at least \(V_j^{-1/d}\), since the absolute norm of their difference is a positive integer. Packing sup balls of half this radius bounds the number by \((1+2k V_j^{1/d})^d\), with Lebesgue volume in real dimension \(d\). Reduction only decreases cardinality. Thus
\[
        \ln |D_j|\le jH+d\ln((1+2k)j) \qquad(j\ge1).                \tag{3}
\]
At \(j=T\), (2), (3) and \(T\ll nm\) give the lower bound on \(TH\) in (1). For \(0<j<T\), splitting the digits at \(j\) gives \(p\le |D_j|\,|D_{T-j}|\). Apply (3) to the second factor and the upper bound on \(TH\) to get \(\ln |D_j|\ge jH-O(m\ln(2n))\). Beyond \(T\) monotonicity gives full coverage, and the lower bound on \(TH\) handles the transition. This proves the whole profile.

## A fixed covering-time criterion for Lehmer's conjecture

For definiteness take \(m=\lfloor\ln(2n)\rfloor\). Lehmer's conjecture is equivalent to the existence of a finite absolute \(C\) such that, for all sufficiently large primes, every multiplier and signed relation specified above satisfies \(D_{\lceil C\ln p\rceil}=\mathbb F_p\). The equivalence still holds if only **simple** field roots are tested. In that case \(k=\lfloor w/2\rfloor\) uses just the number of nonzero coefficients in the measured relation.

Indeed a uniform positive lower bound on \(H\) implies the asserted cover by (1). For the converse, arbitrarily small positive Mahler measures would give nontorsion units of arbitrarily small positive log measure occurring simply in some fixed signed polynomial. To see the simplicity requirement, apply the signed gcd theorem to an input of measure below \(\sqrt3\). Its two signed multiples have an irreducible nontorsion factor of at most the input measure with multiplicity one in their gcd, hence in at least one multiple. Trim and normalize that multiple. Infinitely many primes have a root of this fixed factor (for example primes splitting completely in its splitting field), and all sufficiently large such primes keep the root simple. They also satisfy the required order bound. If the reduced root has order \(i\le2m^2\), then \(p\) divides the nonzero norm of \(\beta^i-1\), whose log is at most \(d\ln2+iH=o(\ln p)\) for this fixed unit \(\beta\). Thus a bound \(T\le C\ln p+1\) would imply \(H\ge1/C\) at each of these arbitrarily small sources, a contradiction. [Existence of signed multiples with a simple small factor](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Unconditionally (1) and Dobrowolski's theorem give \(T\ll\ln p\,(\ln(3m)/\ln\ln(5m))^3\) uniformly for these relations. The uniform constant in \(T/\ln p\) required by the criterion remains open. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## Zeros determined by the observed subset counts

Take \(m=\lfloor\ln(2n)\rfloor\), write \(Q=\ln p\), and for \(1\le u\le n-1\) record the first width \(t_u\) at which at least \(2^u\) residues are reachable. Define the integer polynomial
\[
                  B_{p,W}(z)=\sum_{u=1}^{n-1} z^{t_u}.
\]
The input consists solely of the finite-group counts. If \(d_1\) is the distance from 1 to its nearest complex zero, then, uniformly over the indicated primes and relations,
\[
                        Qd_1=2\pi H\left(1+O\left(\frac{m\ln(2n)}n\right)\right).       \tag{4}
\]
More generally for every fixed \(R>0\), the number of zeros in \(|z-1|\le R/Q\), counted with multiplicity, lies between
\[
         2\left\lfloor\frac{R}{2\pi H}-o(1)\right\rfloor
       \quad\text{and}\quad
         2\left\lfloor\frac{R}{2\pi H}+o(1)\right\rfloor .                              \tag{5}
\]
The errors in these floor bounds tend uniformly to zero. Thus along measures tending to zero the number in that disk is asymptotic to \(R/(\pi H)\). Subtracting the bounds at two fixed radii gives the corresponding count in each annulus, with the same freedom at its boundary.

Indeed the empirical distribution of \(t_u/T\) differs uniformly in cumulative probability from the uniform law on \([0,1]\) by \(O(\epsilon)\), \(\epsilon=m\ln(2n)/n\). Its cumulative count at width \(j\le T\) is exactly \(\lfloor\log_2 |D_j|\rfloor\). Apply (1), use \(TH/Q=1+O(\epsilon)\), and absorb the errors of at most one bit and one time step using \(T^{-1}\ll\epsilon\). Its Abel transform consequently satisfies
\[
 \left|\frac{B_{p,W}(e^{-s/T})}{n-1}-\frac{1-e^{-s}}{s}\right|
                      \ll \epsilon |s| e^{|\Re s|}                     \tag{6}
\]
by integration by parts, with the value at zero understood by continuity. On a circle of radius \(A\epsilon k^2\le1/4\) about \(2\pi i k\), \(k\ne0\), the reference transform has modulus at least a constant times \(A\epsilon |k|\). Rouché's theorem gives exactly one zero in each such disk for sufficiently large absolute \(A\). On bounded \(s\)-disks away from those zeros (6) gives uniform convergence with nonzero reference, including near zero. Exponentiation thus gives (4) from the first pair and the absence of closer zeros. Replacing \(|s|/T\) by \(|1-e^{-s/T}|\) at bounded \(s\) costs relative \(O(1/T)\).

For (5) a zero with \(|z-1|\le R/Q\) has a unique principal parameter \(s=-T\log z\) of size \(O_R(1/H)\). Dimitrov's degree bound makes this \(O_R(m)\). To apply (6) even when \(|\Re s|\) grows, integrate the same derivative more precisely. The error is at most \(C\epsilon |s|\int_0^1 e^{-t\Re s}\,dt\). When \(|\Re s|\ge1\), the reference has modulus at least \(|1-e^{-\Re s}|/|s|\), so the relative error is at most \(C\epsilon |s|^2/|\Re s|=o(1)\) on this range. In \(|\Re s|\le1\) the numerator \(|1-e^{-s}|\) is bounded below by a constant times the distance to \(2\pi i\mathbb Z\), capped at one. Equation (6) therefore places all the zeros in the Rouché disks above, except that a fixed neighborhood of zero is zero-free. Uniformly through \(|k|=O_R(m+1)\) their parameters are \(2\pi i k+O(\epsilon k^2)\). In units of the spacing \(2\pi\), the errors from the root location, the factor \(TH/Q\) and the exponential change of variable are \(O_R(\epsilon(m+1)^2+(m+1)/Q)=o(1)\). This proves (5).

In particular let \(h\) be the infimum of positive log Mahler measures of algebraic units. The minimum of \(Qd_1\) over all qualifying **simple** marks and all primes of bit length \(n\) tends to \(2\pi h\) as \(n\to\infty\). The uniform lower estimate follows from (4). For the upper estimate choose one fixed simple signed witness with measure arbitrarily close to \(h\), by the signed gcd theorem and the known degree-ten example below \(\sqrt3\). Its root primes occur in every sufficiently large dyadic interval by Chebotarev, and the preceding norm estimate guarantees their order bound. The same argument gives limit \(1/h\) for the dyadic maximum of \(T/Q\), interpreted as infinity if \(h=0\). The unknown positive separation in (4) is exactly the Lehmer gap. The zeros here belong to the polynomial of observed first hitting widths.

## One prescribed residue suffices

Let \(a/b\) be any fixed rational in lowest terms with \(b\ge2\), and allow primes not dividing \(b\). Let \(T_{a/b}\) be the first width at which \(a/b\bmod p\) is a sum of \(2k\) ordinary binary subset sums at \(y\), allowing repetitions. Uniformly in the same signed relations and multipliers,
\[
                 H T_{a/b}=\ln p+O_{a,b}(m\ln(2n)).                    \tag{7}
\]
Thus the first hitting width of the single prescribed residue \(2^{-1}\) already yields the measure with the relative error in (1). The alphabet here is the nonnegative interval from zero to \(2k\).

Indeed this alphabet reaches every residue at the same width \(T\), by translation, so \(T_{a/b}\le T\). If an integral word \(U\) with these digits reaches \(a/b\) at width \(j\), the algebraic integer \(bU(\beta)-a\), for \(P(\beta)=0\), is nonzero: a rational algebraic integer is an integer. Its norm is a nonzero multiple of \(p\). Each coordinate is bounded by \((|a|+2bk)\sum_{i<j}|z|^i\), for \(j\ge1\). Consequently the observed expansion itself certifies
\[
                    \ln p\le (j-1)H + d\ln\big((|a|+2bk)j\big).       \tag{8}
\]
The zero-width case is excluded for sufficiently large primes since \(a\ne0\). Apply (8) at the first hit and use (2) and \(T\ll nm\) to prove (7).

There is also a formulation with **no input relation**. Set \(Q=\ln p\), \(K_p=\lceil A\sqrt{\ln(2Q)}\rceil\) for a sufficiently large absolute \(A\). For every \(y\) of order greater than \(Q^2\), let \(L_p(y)\) be the first width at which \(2^{-1}\bmod p\) lies in \(K_p S_j(y)\). Then
\[
       \lim_{N\to\infty}\ \max_{2^{N-1}<p<2^N}
             \max_{\operatorname{ord}_p(y)>Q^2} \frac{L_p(y)}{Q}
                         =\frac1h.                                    \tag{9}
\]
Under \(h>0\), the high-order cube-covering bound at the logarithmic width gives full coverage by \(\lceil Q/h\rceil\) at every eligible mark, hence also the upper bound for this one target. The newer weakly stable cube estimate permits precisely the square-root-logarithmic alphabet here. For the reverse bound take any fixed nontorsion unit of log measure \(H\). A positive proportion of each sufficiently large prime dyad splits its field. The prime divisors of the norms of \(\beta^i-1\) for \(i\le (N\ln2)^2\) exclude only polynomially many primes in \(N\), by \(\ln |N(\beta^i-1)|\le iH+d\ln2\). At each surviving root (8) applies with \(2k\) replaced by \(K_p\), whether or not a short relation was supplied. If \(L_p(y)\le 2Q/H\) its logarithmic correction is \(O_\beta(\ln Q)\), and a larger hitting time already exceeds the required lower bound. Hence the dyadic lower limit is at least \(1/H\). Taking the infimum of \(H\) proves (9), also when \(h=0\). The same reasoning works at any fixed nonintegral rational target. [Upper bound for all the multipliers at the high-order cutoff](the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/abs/2610.29238)

Equivalently, a proof that the congruence \(2\sum_{i<\lceil C\ln p\rceil} a_i y^i=1\pmod p\) with \(0\le a_i\le K_p\) is always solvable at these orders for some absolute \(C\) would prove Lehmer's conjecture. Formula (8) explains why a uniform bound for just this residue suffices.


## Fewer binary copies for a sparse relation

For an integral multiple \(F=AP\) as in the covering argument, set \(E_F=\{i:[T^i]F\ne0\}\), \(u=|E_F|\) and \(D_F=|E_F-E_F|-1\le u(u-1)\). Define
\[
 s_F=\min\!\left\{\frac{\|F\|_1}{2},
       \|F\|_2\sqrt{\frac{\ln(2e(D_F+1))}{2}}\right\},
 \qquad k_F=\max\{1,\lceil s_F-\tfrac12\rceil\}.
\]
Use the alphabet \([-k_F,k_F]\cap\mathbb Z\). With \(B=\|F\|_1\), the sufficient covering condition at every \(j\ge L=\deg F\) becomes
\[
              (k_F+1-s_F)^d e^H V_j>p(dB)^d V_L .
\]
The factor \(B\) on the right still comes from interpolation. The margin on the left is at least \(1/2\), and \(k_F\le\max(1,\lfloor B/2\rfloor)\). Thus (1)–(8) hold with the new alphabet in each observation under their stated hypotheses, for either choice of derivative described here.

Indeed set \(\lambda=k_F+1-s_F\). The real interpolation in the covering proof gives, for each residue, an integral \(B_0\) and a real word \(W_0\) of degree less than \(j\) and coefficient height strictly below \(\lambda\), with \(AB_0-W_0=FC\) and \(C=0\) or \(\deg C<j-L\). Round each coefficient of \(C\) independently to one of its adjacent integers with its expectation equal to that coefficient. For an output position \(i\), the coefficient of \(F(C-C_0)\) is a sum of centered independent variables whose ranges have lengths at most \(|[T^\ell]F|\), \(\ell\in E_F\). Hoeffding's inequality bounds the probability of absolute error greater than \(t\) by \(2\exp(-2t^2/\|F\|_2^2)\). The bad event at \(i\) shares a rounding variable only with output positions in \(i+(E_F-E_F)\). It is jointly independent of all events outside that set. At \(t=\|F\|_2\sqrt{\ln(2e(D_F+1))/2}\) the symmetric Lovász local lemma therefore gives a rounding with all errors at most \(t\), for every word length \(j\). Nearest-integer rounding separately gives the bound \(B/2\), proving the claimed \(s_F\). All coefficients of the integral word \(AB_0-FC_0\) now have absolute value strictly below \(\lambda+s_F=k_F+1\). Its field value is \(A(y)B_0(y)\), and \(A(y)\ne0\). [Real interpolation and reduction-ideal covering proof](../../solved-conjectures/research/lehmer-mahler-measure/how-a-short-recurrence-controls-coverage-at-each-reduction.md#covering-a-reduction-ideal) · [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830)

In particular, for a simple signed return with \(w\) occupied sites one may use
\[
       2k_F\le
       \min\!\left\{w,\ 1+\sqrt{2w\ln(2e(1+w(w-1)))}\right\}
\]
ordinary binary copies. Here \(F=W\), \(\|F\|_2=\sqrt w\), and one may minimize over the eligible simple returns in the given window. At every width \(j\) the sharp comparison of digit alphabets also gives \(\ln |S_j(y)|\ge \ln |D_j|/\log_2(2k_F+1)\) for the single original binary word. [Comparison of digit alphabets](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)

For a multiple root an optional compression reduces the derivative cost. Put \(g=\gcd\{i:[T^i]W\ne0\}\), write \(W(T)=V(T^g)\), and let \(M=\deg V\le m/g\). Because \(p>m\), both \(T\mapsto T^g\) at \(y\) and its characteristic-zero counterpart at \(\alpha\), a root of \(P\), have nonzero derivative. Thus \(V\) has multiplicity \(r\) at \(y^g\) and at \(\alpha^g\). The polynomial \(F(T)=V^{[r-1]}(T^g)\) has a simple zero at both original points. It has degree at most \(m\), at most \(w\) occupied sites, and
\[
             \|F\|_1\le w\binom M{r-1},\qquad
             \|F\|_2\le\sqrt w\binom M{r-1}.
\]
In particular \(B\le(m+1)^r\), so (2) applies unchanged. The multiplicity itself satisfies \(r\le w-d_E\), where \(d_E\) is the rational dimension spanned by the \(\alpha^i\) on the occupied sites \(E\) of \(W\). Indeed the \(r\) rows \(\big([T^i]W\binom i j\big)_{i\in E}\), \(0\le j<r\), all give rational relations by evaluation of the Hasse derivatives at \(\alpha\). They are independent by the Vandermonde determinant on distinct occupied exponents (and \(r<w\), since the first \(w\) such rows already have full rank). A support with just one independent rational relation therefore always admits the simple-root estimate.

## How many multipliers can miss the same prescribed residue

Fix \(C>0\) and a nontorsion unit \(\beta\) of degree \(d\) and log measure \(H\) with \(CH<1\). Write \(X=2^{n-1}\), \(J=\lceil C\ln(2X)\rceil\). More generally than in (9), take one digit cap \(K=K(X)\to\infty\) per dyad with \(\ln K=o(\ln X)\). For any fixed \(b\) with \(0<b<(1-CH)/d\), put \(R=\lfloor b\ln X/\ln K\rfloor\). For all but
\[
                    X^{CH+db+o(1)}                                    \tag{10}
\]
primes in the dyad, every reduction \(z\) of \(\beta\) and every solution \(y^r=z\) for \(1\le r\le R\) misses \(2^{-1}\) in \(K S_J(y)\).

To verify (10), write a digit polynomial as \(U(T)=\sum_{i<r}T^i U_i(T^r)\). For each lane choose only one digit polynomial per distinct native value \(U_i(\beta)\). All representatives of that value evaluate identically at every reduction of \(\beta\). At lane length \(v\), the packing argument in (3) bounds the number of choices by \(((1+2K)v)^d e^{vH}\), with one choice for an empty lane. Consequently at a given \(r\) at most
\[
                  e^{JH}[(1+2K)(1+J/r)]^{dr}
\]
representative tuples can occur. Uniformly through \(r\le R\) this is \(X^{CH+db+o(1)}\), since \(r\ln(1+J/r)\) increases with \(r\) and \(R\ln(1+J/R)=o(\ln X)\). For each tuple, \(\operatorname{Res}(P(T^r),2U(T)-1)\) is a nonzero integer. Here \(P\) is the minimal polynomial of \(\beta\), and every root of \(P(T^r)\) is integral, precluding a value of \(1/2\). Its logarithmic absolute value is at most \(dr\ln(1+2KJ)+JH\), by the product formula over the roots of \(P(T^r)\), whose Mahler measure is \(e^H\). A modular hit forces \(p\) to divide this resultant for one representative tuple. Each tuple accounts for at most a polynomial in \(\ln X\) dyadic primes, and \(R=O(\ln X)\), which proves (10).

For every fixed \(A_0\), a positive fraction of the primes in each sufficiently large dyad therefore has more than \(A_0\ln X/\ln K\) **distinct multipliers of order greater than \(\sqrt p\)** missing that one residue. For clarity, the multiplicity is obtained by taking a fixed squarefree integer \(D\). On a proportion \(\gg 1/(d D\varphi(D))\) of each dyad there is a reduction \(z\) whose index in \(\mathbb F_p^\times\) is divisible by \(D\), and whose order exceeds \(\sqrt p\). For \(e\mid D\) take \(r=ev\le R\) with \(v\) coprime to \(p-1\). Then \(\gcd(r,p-1)=e\), so exactly \(e\) distinct roots solve \(y^r=z\). Roots from different \(r\)'s are distinct since each order exceeds \(R\). On at least half the specified proportion, each interval \(R/(2e)<v\le R/e\) has \(\gg R/(e\ln(2dD))\) such coprime integers for large \(X\). This is the fixed-denominator sieve: exclude primes through a fixed polynomial in \(2dD\) by periodicity and Mertens, and use Brun–Titchmarsh and Markov on the reciprocal sum of the larger primes dividing \(p-1\). The implied constant is absolute on increasing that polynomial by an absolute fixed factor. The total number of distinct roots is then \(\gg R\,\#\{e:e\mid D\}/\ln(2dD)\). Products of successive primes make this last divisor factor arbitrarily large. The exceptional primes in (10) have vanishing dyadic proportion for each such fixed choice. [Splitting and coprimality sieve with constants](a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width)

For the digit alphabet in (9) it follows that (9) persists if at each prime any fixed multiple of \(\ln p/\ln K_p\) multipliers may be discarded, even using only orders above \(\sqrt p\). Indeed on each dyad take \(K\) to be the largest \(K_p\) there. The ratio of \(\ln K_p\) to \(\ln K\) tends uniformly to one. The survival result applies for every \(C<1/h\), by choosing a fixed unit with \(CH<1\). The upper bound under a gap applies unchanged. In particular a bound on the number of exceptions to the single-target test on a density-one set of primes would already suffice if that number is \(O(\ln p/\ln K_p)\) for one fixed width coefficient \(C\).
