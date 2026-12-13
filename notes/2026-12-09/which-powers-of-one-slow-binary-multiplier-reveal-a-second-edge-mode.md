# Which powers of one slow binary multiplier reveal a second edge mode?

Put \(n=\lceil\log_2p\rceil\), and let \(Y_n(v)\) count the distinct binary subset sums on \(1,v,\ldots,v^{n-1}\). Write \(C_n(v)\) for the probability that two independent fair words give the same sum. Write \(N_n(v)\) for the number of eigenvalues of the self-adjoint part of the zero-punctured difference walk \(a\mapsto va+B-B'\) at least \(\cos(\pi/(n+1))\), with multiplicity.

There is an explicit example in which, at the same prime, the positions of slow binary growth and the positions with a second edge eigenvalue differ. Write \(\phi=(1+\sqrt5)/2\). On a positive proportion of the primes in every large dyad there are a prime integer \(k\sim n/\sqrt{\ln n}\) and a multiplier \(x\) of order \(>\sqrt p\) such that \(x^k=z\) is a reduction of \(\phi\), with \(x,z\) of the same order. The following statements hold together.
\[
 \begin{aligned}
 &Y_n(x)=p^{\log_2\phi+o(1)},\qquad Y_n(x^k)=p^{\log_2\phi+o(1)},\\
 &Y_n(x^j)\ge C_n(x^j)^{-1}\ge p^{4/5-o(1)}
          \quad(1\le j\le p^{1/10},\ j\notin\{1,k\}),\\
 &N_n(x^j)=1 \quad(1\le j\le p^{1/10},\ j\ne k),\qquad
   N_n(x^k)\asymp p^{\,1-\log_2\phi}.                                  \tag{1}
 \end{aligned}
\]
Thus \(1\) and \(k\) are the only two positions in this power interval with fewer than \(p^{3/4}\) distinct subset sums for all sufficiently large chosen primes. Only \(k\) has a second edge eigenvalue. The two slower positions have exactly the native binary partitions described below.

## A fixed unit and a power interval

The argument works for any fixed nontorsion algebraic unit \(\alpha\) with \(H=\ln M(\alpha)<\ln2\). At a reduction write \(z\) for its value, and choose \(x\) with \(x^k=z\) as below. Fix \(0<\gamma<1/2\). The complete list in \(1\le j\le p^\gamma\) with \(N_n(x^j)\ge2\) is
\[
               \{\,k a : a\ge1,\ H_a=\ln M(\alpha^a)<\ln2\,\}.         \tag{2}
\]
This is a fixed finite list of multiples of \(k\), because \(H_a\ge aH/[\mathbb Q(\alpha):\mathbb Q]\). At those points
\[
                    N_n(x^{ka})\asymp_{\alpha,a}
                       p e^{-nH_a} n^{-3u_a/2},
\]
where \(u_a\) is the number of neutral conjugates of \(\alpha^a\).

Choose one conjugate \(\beta\) of \(\alpha\) with \(|\beta|>1\), and an integer \(A\) with \(|\beta|^A\ge2\). Outside the two finite lists of positions \(a\) and \(ka\), \(1\le a<A\), the same primes satisfy, uniformly for \(1\le j\le p^\gamma\),
\[
                 C_n(x^j)\le p^{-1+2\gamma+o(1)}.                       \tag{3}
\]
At \(1,k\) themselves the entire binary equality partitions lift. At \(k\) this is the width-\(n\) partition of \(\alpha\). At \(1\), split the positions into their \(k\) residue classes modulo \(k\); the full partition is the product of the shorter native partitions at \(\alpha\). In particular \(n^{-1}\ln Y_n(x)\) and \(n^{-1}\ln Y_n(z)\) both tend to the same native support rate \(\lim_m m^{-1}\ln Y_m(\alpha)\). Existence of this rate follows by subadditivity. The normalized fair collision exponents also have the same limit, by subadditivity of \(-\ln C_m(\alpha)\).

## One radical at the same prime

On \(X<p\le2X\) choose a prime \(k\sim(\log_2 X)/\sqrt{\ln\ln X}\) by the prime number theorem. This \(k\) works throughout the dyad. A positive proportion of primes have a reduction \(z\) of the fixed \(\alpha\) of order \(>\sqrt p\). One may split completely in the normal closure and exclude small orders using the norm-product and shifted-prime divisor-interval estimates. Primes \(p\equiv1\bmod k\) number \(o(X/\ln X)\) by Brun–Titchmarsh. At the remaining primes raising to \(k\) is an automorphism of \(\mathbb F_p^\times\), so \(x\) is uniquely specified and has the same order as \(z\). All subsequent exceptional sets are \(o(X/\ln X)\). [High-order prime reductions](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

Let \(P_a\) be the monic minimal polynomial of \(\alpha^a\). For \(k\nmid j\) the polynomial \(P_j(T^k)\) is irreducible over \(\mathbb Q\) for all sufficiently large dyads, simultaneously in \(j\). The fixed unit \(\alpha\) cannot be a \(k\)-th power in its own field for primes \(k\) tending to infinity, by the finitely generated unit group. If \(\alpha^j\) were a \(k\)-th power in \(\mathbb Q(\alpha^j)\), Bezout and \((j,k)=1\) would make \(\alpha\) a \(k\)-th power in \(\mathbb Q(\alpha)\). For a prime \(k\), a root of \(T^k-\alpha^j\) of relative degree \(d'<k\) would give \(\alpha^{j d'}\) a \(k\)-th root in the base field by the norm, implying \(\alpha^j\) is a \(k\)-th power there. Hence the relative degree is \(k\), proving the assertion.

For \(k\nmid j\) the multiplier \(x^j\) is accordingly a root of \(F_j=P_j(T^k)\). For \(j=ka\) it is a root of \(F_j=P_a\). At a complex root in the first case the \(k\) lanes with stride \(k\) use the same base \(\alpha^j\), up to conjugacy; their coefficients in the relative power basis are independent. Consequently all native width-\(n\) binary words have distinct endpoints if \(|\beta|^j\ge2\), by dominance on each lane. At \(j=ka\) the same holds if \(|\beta|^a\ge2\).

## How many additional collisions can a prime introduce?

For \(k\nmid j\) we have \(\deg F_j\le kd\) and \(\ln M(F_j)=H_j\le jH\), with \(d=[\mathbb Q(\alpha):\mathbb Q]\). These same upper bounds apply when \(k\mid j\). A signed binary difference \(W\) of degree below \(n\) that is nonzero natively can vanish at a root of \(F_j\bmod p\) only if the prime divides a nonzero resultant, with
\[
             \ln|\operatorname{Res}(F_j,W)|\le njH+kd\ln n .
\]
In a fixed dyad this resultant has \(O_\alpha(j+\ln n+1)\) prime divisors. For \(j\) outside the two exceptional lists in (3), every distinct word pair gives a nonzero native difference. Weight the pairs by their fair probabilities. The sum over the dyadic primes of the maximum additional collision probability over the reduction roots is \(O_\alpha(j+\ln n+1)\). This follows by moving the upper bound for the maximum inside the sum over pairs and counting a prime once per pair. Perform the calculation for each possible \(n\) in the dyad and sum over \(j\le U=\lceil(2X)^\gamma\rceil\). Outside \(O_\alpha(X/(\ln X)^3)\) primes, simultaneously for the whole power interval all the extra collision probabilities are \(O_\alpha(U^2(\ln X)^5/X)\), by Markov's inequality. Adding the identical pairs of probability \(2^{-n}\) proves (3). The same argument for a prescribed subpower \(U=p^{o(1)}\) with a uniform dyadic cap gives \(p^{-1+o(1)}\) at the tested ordinary positions.

For the exact lift at \(j=1\), count native **values** of all signed words, once per value. At the fixed \(\alpha\), the signed words on \(m\) sites have at most \(\exp(mH+O_\alpha(\ln(2+m)))\) values. The conjugate coordinate ranges have radii at most \(m\max(1,|\alpha_i|^{m-1})\), and differences of distinct native endpoints have nonzero integer norm. Partitioning the ranges into cells of diameter less than one gives the bound. At the radical, taking the product over its \(k\) lanes gives at most \(\exp(nH+O_\alpha(k\ln(2+n/k)))=\exp(nH+o(n))\) possible signed values. Each nonzero value, represented by one signed polynomial, costs \(O_\alpha(1+\ln n)\) primes by the same resultant bound. Different representatives of one native value are congruent at every reduction since \(F_1\) is monic. The total excluded cost is \(X^{H/\ln2+o(1)}=o(X/\ln X)\). At \(z\) the direct resultant bound \(nH+d\ln n<\ln p\) already gives exact transfer. The lane lengths are \(\lfloor n/k\rfloor,\lceil n/k\rceil\), both tending to infinity, which proves the support and fair collision rate assertions.

## Locating every second eigenvalue

If \(N_n(v)\ge2\), the all-prime edge inverse supplies a primitive irreducible factor \(D\) marked at \(v\), with \(\deg D=O(n/\ln n)\) and \(\ln M(D)\le\ln2+o(1)\). This follows from (2a) of the edge inverse and \(L=\ln(p/N_n)\le\ln p\). Its proof uses the order bound only to ensure long cycles and to exclude cyclotomic factors; order \(>2n^2+10\) suffices here. For \(v=x^j,\ j\le p^\gamma\), the order exceeds \(\sqrt p/j>p^{1/2-\gamma}\), so both conditions hold. [All-prime inverse and its rank bound](the-sharp-worst-edge-count-at-the-binary-width.md#counting-those-windows-at-every-prime)

There are only \(\exp(O(n/\ln n))=X^{o(1)}\) possible \(D\) across the dyad by the bounded-Mahler-measure count for integer polynomials at fixed measure bound. For each candidate and each \(1\le j\le U\), if \(D\ne F_j\) after normalization to positive leading coefficient, the resultant is nonzero. By evaluating \(F_j\) at the roots of \(D\), its logarithmic magnitude is at most
\[
       (\deg F_j)\ln M(D)+(\deg D)\ln\|F_j\|_1
                    \ll_\alpha k+(j+1)n/\ln n.
\]
Indeed \(\|P_j(T^k)\|_1=\|P_j\|_1\le2^d e^{jH}\). The total number of dyadic primes dividing any of these nonzero resultants is at most \(X^{2\gamma+o(1)}\), after summing over \(j\) and the catalogue. Exclude them. [Dubickas and Konyagin, *On the number of polynomials of bounded measure*](https://doi.org/10.4064/aa-86-4-325-342)

At every surviving root with a second eigenvalue one must now have \(D=F_j\). If \(k\nmid j\), then \(\deg F_j\ge k\gg n/\ln n\), which is impossible. If \(j=ka\), then \(H_a\le\ln2+o(1)\) bounds \(a\) by a fixed constant. No \(H_a\) equals \(\ln2\): the Mahler measure of an algebraic unit is an algebraic unit, being up to sign a product of conjugate units. Thus eventually \(H_a<\ln2\). Conversely each of these fixed \(a\) contributes the stated large count at \(z^a\) by the fixed-source eigenvalue estimate. The constant test vector on the punctured space gives at least one mode at every multiplier. This proves (2). [Fixed-source count with neutral conjugates](neutral-conjugates-and-the-last-edge-modes-of-synchronized-binary-walks.md)

For \(\alpha=\phi\), one may take \(A=2\). All positive powers retain degree two and \(H_a=a\ln\phi\). Only \(a=1\) has \(H_a<\ln2\), with \(u_1=0\). Also \(\lim_m m^{-1}\ln Y_m(\phi)=\ln\phi\). The largest gap between successive real subset sums is at most one by induction on the length, since the new weight is no greater than one plus the sum of the previous weights. The real range grows as \(\phi^m\), and the native upper count gives the reverse exponent. This proves (1).

The two golden-ratio support cardinalities can also be given exactly. With \(n=km+r\), \(0\le r<k\), and Fibonacci numbers \(F_1=F_2=1\), they are
\[
 Y_n(x)=(F_{m+3}-1)^{k-r}(F_{m+4}-1)^r,\qquad Y_n(z)=F_{n+3}-1 .
\]
This follows from the native Fibonacci count on each lane and the exact lift. [Native count by the carrying rule](../../solved-conjectures/research/lehmer-mahler-measure/counting-eigenvalues-at-the-edge-of-the-binary-affine-walk.md#a-pair-that-the-directed-spectrum-cannot-distinguish)

## Varying the prime exponent while keeping the binary support rate

On the same positive proportion of primes the exponent at the radical can in fact be tuned continuously on the logarithmic scale. Use **all** primes \(k\) in \([n/(\ln n)^2,\,2n/\sqrt{\ln n}]\), define \(x_k\) by \(x_k^k=z\), and keep \(z\) fixed throughout. Uniformly in these \(k\), both \(x_k\) and \(z\) have the support rate of \(\alpha\). For every fixed \(a\) with \(H_a<\ln2\), write \(d_a=\deg P_a\). Then
\[
 \frac{\ln N_n(x_k^a)}{n}
       =\left(\ln2-H_a-\frac{k d_a\ln n}{n}\right)_++o(1).             \tag{4}
\]
Every \(1\le j\le p^\gamma\) with a second eigenvalue belongs to the two finite lists \(a,ka\) with \(H_a<\ln2\); equation (3) remains simultaneous for this whole choice of radicals. The upper endpoint in (1) is thus one instance of a family with the same asymptotic binary support and differing spectral exponents. In particular the golden-ratio exponent at \(x_k\) is \((\ln2-\ln\phi-2k\ln n/n)_++o(1)\) when normalized by \(n\).

For simultaneity each dyad needs only \(O(\ln X)\) choices of \(k\); this adds a polynomial in \(\ln X\) to the previous screens and to the Markov threshold. To ensure all these powers are invertible, enlarge the interval slightly to cover the dyad. Brun–Titchmarsh bounds the excluded proportion by a constant times \(\sum_{k\ {\rm prime}}1/(k-1)\) over the enlarged interval. The prime reciprocal estimate, or dyadic summation of Chebyshev's bound, gives \(O(\ln\ln n/\ln n)=o(1)\). The resultant sieve hence identifies every large-count polynomial \(D\) with \(F_j\) whenever \(N_n\ge2\), even though at these smaller \(k\) the degree alone no longer excludes \(D=F_j\). Now \(H_a\) for all positions of either form with a second eigenvalue is at most \(\ln2+o(1)\), bounding \(a\) and excluding equality exactly as above. At \(j=a\) the marked polynomial has degree \(kd_a\). Whenever \(N_n(x_k^a)\ge p^\eta\), the full degree estimate (2b) of the all-prime inverse gives the upper bound in (4). Along such a subsequence \(kd_a=O(n/\ln n)\), so all errors are \(o(n)\). The subsequence argument for each fixed \(\eta>0\) gives the displayed upper bound uniformly, including when the positive part vanishes.

For the lower bound use the native torus of the radical, which is the product of \(k\) tori of the base \(\alpha^a\) in the relative power basis. Use a window of length \(m'=\lceil n+n/\ln n\rceil\) and require all phases to have magnitude at most \(\delta=1/(n\ln n)\). On a lane of length \(l\) the first and last Vandermonde boxes supply Haar measure at least \(c_a\delta^{d_a}e^{-lH_a}\), by placing the conjugate coefficients in radii proportional to \(\delta\min(1,|\lambda|^{-l})\). All lane lengths tend to infinity uniformly. Averaging translates of a half-size product box over the \(p\) prime characters and subtracting one point shows that the number of such starts, including zero, is at least
\[
                   p\,e^{-m'H_a}(c'_a\delta^{d_a})^k .
\]
Whenever the claimed exponent is bounded below by a positive constant we have \(k=O(n/\ln n)\), making the logarithm of this expression \(\ln p-nH_a-kd_a\ln n+o(n)\), uniformly. Greedily retain disjoint \(m'\)-vertex paths with at least one vacant vertex between any two, losing a factor \(O(n)\). The multiplicative order exceeds \(2m'\) since \(a\) is fixed and \(x_k\) has order \(>\sqrt p\). The sine test has Rayleigh quotient at least \((1-O(\delta^2))\cos(\pi/(m'+1))>\cos(\pi/(n+1))\). Interlacing costs at most one mode after puncturing. The constant test already gives \(\ln N_n\ge0\), proving (4) throughout.

If Lehmer fails, take a succession of fixed nontorsion units with \(H\to0\) and choose primes sufficiently far out at each unit. Then \(Y_n(x),Y_n(x^k)=p^{o(1)}\) at two generators of the same subgroup, while \(N_n(x)=1\) and \(N_n(x^k)=p^{1-o(1)}\). Thus under the hypothesized failure the original multiplier can have arbitrarily slow binary growth and exactly one edge mode. The extremal equivalence over multipliers at all primes remains intact. A uniform positive lower bound for the original consecutive binary support is open.

## A lower bound for a common list of spectral tests

Fix \(\gamma=1/10\). On a positive proportion of primes, any set of exponents \(J_p\subseteq[1,p^\gamma]\) with the following guarantee must have size \(\gg n/\ln n\): for every multiplier \(v\) of order \(>\sqrt p\) with \(Y_n(v)<p^{3/4}\), some \(j\in J_p\) has \(N_n(v^j)\ge2\). The list may depend on the prime. It must serve all the slow multipliers at that prime.

Use \(\alpha=\phi\) and take every prime \(k\) between \(n/(2L)\) and \(n/L\), for a sufficiently large fixed integer \(L\). The previous argument removing divisors of \(p-1\) works simultaneously for these \(k\) too. The resultant screen for (2) only requires \(k=O(n)\) and \(k\gg n/\ln n\); it gives the unique detecting exponent \(j=k\) for each \(x_k\). For the support upper bound the lane lengths are between \(L-1\) and \(2L+1\). Choose \(L\) so that all such native golden-ratio supports have \(\ln Y_m(\phi)/m<(3/4)\ln2\) by a fixed margin. The product of the lane sizes bounds the reduced support from above, so \(Y_n(x_k)<p^{3/4}\). Every prime \(k\) in the interval must therefore belong to \(J_p\), giving the stated cost by the prime number theorem.

If Lehmer fails, the same lower bound holds with \(p^{3/4}\) replaced by any fixed \(p^\epsilon\), with constants and prime proportion depending on \(\epsilon\). Take \(H<\epsilon\ln2/2\), then fix \(L\) large enough using the native support upper rate at most \(H\). At each \(k\) the detecting exponents are precisely \(ka\) for \(a\) in the fixed finite set \(H_a<\ln2\). These sets are disjoint for different tested primes \(k\), since eventually all the \(a\) are smaller than the least such prime. Again at least one distinct test per radical is needed.

The order of this list-size bound is attained on the radical family itself. Fix a base \(\alpha\) with \(H<\ln2\), its high-order reduction \(z\), and \(K>0\). For every sufficiently large such prime there is a list of \(O_{\alpha,K}(n/\ln n)\) exponents that detects a second mode for **every** \(v\) satisfying \(v^k=z\) for some \(1\le k\le Kn\). This upper statement allows composite radical orders and does not require knowing which \(k\) belongs to a given \(v\).

Choose a small fixed \(c>0\) with \(H+c d<\ln2\). If \(w^b=z\) with \(b\le c n/\ln n\), the same independent-lane boxes used for (4) give \(N_n(w)\ge e^{c' n}\) for a fixed \(c'>0\). For composite \(b\), take the additive module of \(\mathbb Z[\alpha][T]/(T^b-\alpha)\), free in the \(b\) residue lanes because the polynomial is monic. Evaluation at \(w\) and \(z\) provides the \(p\) prime characters and translation averaging applies even when this ring is not a field. The order of \(w\) is at least that of \(z\).

Take \(D=\lceil(2K/c)\ln n\rceil\). Include \(1\), all integers through \(D^2\), and all primes through \(Kn\). If \(k\le c n/\ln n\) use \(j=1\). Otherwise if some prime divisor of \(k\) is at least \(D\), take it as \(j\). If every prime divisor is smaller than \(D\), multiply the prime factors with repetitions until first reaching \(D\), obtaining a divisor \(D\le j\le D^2\). In both cases \(b=k/j\le c n/\ln n\) and \((v^j)^b=z\). The prime number theorem bounds the list size as claimed. Thus on the golden-ratio radical family of orders \(k\le Kn\) the smallest common list for the marks with \(Y_n(v)<p^{3/4}\) has order \(n/\ln n\) on the primes constructed above.
