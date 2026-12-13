# The digit probability at which the empty sum stops being heaviest

Let \(\rho=e^h>1\) be a positive real radix. Choose each of the first \(n\) powers independently with probability \(q\), and write \(\mu_{n,q}\) for the sum law. The empty subset is the only way to get zero. There is an exact threshold \(q_*(\rho)\) for zero to be a heaviest endpoint at **every** width. At a Salem source it satisfies
\[
        \frac{e^h-1}{2e^h-1}\le q_*(\rho)\le 1-e^{-h}.                       \tag{1}
\]
In particular, for hypothetical Salem numbers approaching one, the threshold is \(h+O(h^2)\) with absolute error constants. The bounds follow from positive representation counts at a prescribed target. They do not require effective constants in a unit equation.

## The threshold at every width

Let \(R_j(y)\) count the representations of \(y>0\) by \(j\) distinct powers with arbitrary integer exponents. Set \(C_+=\sup_{j\ge1,\,y>0} R_j(y)^{1/j}\). This is finite and at least one. Distinct independent dictionaries at the same target can be concatenated on disjoint shifted intervals. In particular this gives the following weighted version, including its endpoint:
\[
 \sup_y\sum_{j\ge0}R_j(y)z^j=1
                 \qquad (0\le z\le 1/C_+).
\]
Here the empty representation counts once at zero. For \(0<z<1/C_+\) each target's series is bounded by the same geometric series. A finite dictionary of weight greater than one would give arbitrarily large weights by concatenating copies. Taking finite subfamilies and then increasing \(z\) gives the endpoint. If \(z>1/C_+\), some finite dictionary at a single weight \(j\) already has total weight greater than one, directly by the definition of the supremum. [Critical series and the counting argument](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md#the-total-contribution-of-masks-admitting-a-skew-signing)

At odds \(z=q/(1-q)\), the mass of each endpoint divided by \((1-q)^n\) is its dictionary weight on the first \(n\) powers. A finite dictionary on arbitrary integer exponents fits in such an interval after one shift and multiplication of its target by the same power. Consequently
\[
 q_*=\frac1{1+C_+},\qquad
 \|\mu_{n,q}\|_\infty=(1-q)^n \quad (q\le q_*,\ n\ge1).
                                                                    \tag{2}
\]
For every \(q_*<q<1\), there exist constants \(L\ge1\) and \(A>1\), depending on \(q,\rho\), such that \(\|\mu_{n,q}\|_\infty\ge(1-q)^n A^{\lfloor n/L\rfloor}\) for all \(n\). Repeat a witnessing dictionary on consecutive disjoint intervals of length \(L\). The finitely observed thresholds consequently converge to \(q_*\) from above: their defining collection of dictionaries increases with \(n\).

For every positive real radix, \(C_+\le (1-e^{-h})^{-1}=1+(e^h-1)^{-1}\). To see this, put \(D=(1-e^{-h})^{-1}\). For a representation of target \(y>0\), choose a digit \(z\) with weight \(z/y\), summing to one within each representation. Over all powers \(z\le y\), the sum of those weights is at most \(D\) by a geometric series. Deleting the chosen digit leaves a prescribed target, so induction gives \(R_j(y)\le D^{j-1}\) starting at \(R_1\le1\). At a Salem source the volume bound on the number of binary endpoints gives \(C_+\ge(e^h-1)^{-1}\). These bounds give (1). We use the slightly weaker \(D\le1+1/h\) in the uniform estimates that follow. [Positive-digit counting and range, (5)](how-the-two-real-targets-limit-positive-representations-at-a-salem-number.md) · [Salem capacity lower bound](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md#positive-representations-and-reduction-at-a-prime)

## A uniform bound on the heaviest endpoint across digit probabilities

Write \(K_n(q)=-\ln\|\mu_{n,q}\|_\infty\) and \(b=\min(q,1-q)\). Reflection about the sum of all the powers gives \(K_n(q)=K_n(b)\). At a Salem source \(0<h\le1/100\), for every \(n\) and \(q\),
\[
 \min\{-\ln(1-b),h\}-4h^2
 \ \le\ \frac{K_n(q)}n
 \ \le\ \min\!\left\{-\ln(1-b),\ h+O_\rho(\ln(n+1)/n)\right\}.       \tag{3}
\]
The lower bound is valid for every positive real radix in this range. The upper uses the empty word at parameter \(b\) and the native volume bound on the number of possible endpoints. Thus the min-entropy per site at a Salem source differs from the displayed minimum by at most \(4h^2\) in the infinite-width limit. The limit exists by subadditivity, since the product of the heaviest masses of two consecutive blocks is a lower bound for the heaviest mass of their sum.

For the lower bound put \(q_0=h/(1+2h)\). For \(b\le q_0\), (2) gives equality with \(-\ln(1-b)\). For \(q_0\le b\le3h\), generate each digit by fixing it to one with probability \(s=(b-q_0)/(1-q_0)\), and otherwise sampling a fresh digit at \(q_0\). Given the fixed sites, the remaining dictionary is contained in the full dictionary of all positive powers. Its heaviest mass is at most \((1-q_0)^{\#\text{ remaining sites}}\). Averaging gives a bound of \((1-\theta)^n\), where
\[
          \theta=(1-s)q_0 = h(1-b)/(1+h)\ge h-4h^2 .
\]

For \(3h\le b\le1/2\), use Fourier inversion on the compact dual of the discrete abelian group generated by the powers. The squared modulus of one Bernoulli characteristic factor is \(1-4b(1-b)u\), where \(u=\sin^2(\arg\chi(\rho^i)/2)\in[0,1]\). Since \(b(1-b)\ge2q_0(1-q_0)\), the factor's modulus at \(b\) is at most its squared modulus at \(q_0\). This follows by squaring, with both sides nonnegative. Integration yields
\[
       \|\mu_{n,b}\|_\infty\le \int|\widehat\mu_{n,b}|
            \le\int|\widehat\mu_{n,q_0}|^2
            =\sum_y\mu_{n,q_0}(y)^2\le(1-q_0)^n .
\]
This proves (3). For all \(b\ge q_0\), the collision and Shannon entropies also lie between \(n(h-4h^2)\) and \(nh+O_\rho(\ln(n+1))\), using the same peak bound (including at \(b=q_0\)) and the support bound. In particular, a digit density of order \(h\) already attains the first-order entropy per site of fair digits.

The critical series also gives a bound for every real Rényi order \(a>1\). At a single target, apply Hölder to the finite positive dictionary using weights \(C_+^{-|I|}\), whose sum is at most one. This yields
\[
 \sum_y\mu_{n,q}(y)^a \le
                  \left[(1-q)^a+C_+^{a-1}q^a\right]^n .
\]
In particular, if \(q=ch\) with fixed \(0<c<1\), the collision entropy per site is at least \((2c-c^2)h-O_c(h^2)\). At \(q\ge q_0\) up to one half, the peak bound above already gives \(h-O(h^2)\).

## The entire range of prescribed subset sizes

Let \(K_{n,j}\) be minus the log of the largest endpoint probability for the uniform \(j\)-subset. Put \(k=\min(j,n-j)\), \(s=k/n\), \(r_h=1-e^{-h}\), and \(B(s)=-s\ln s-(1-s)\ln(1-s)\), with the usual endpoint convention. For a Salem source with \(h\le1/100\), uniformly in \(j\),
\[
 \frac{K_{n,j}}n=
 \begin{cases}
   B(s)+s\ln(e^h-1),&0\le s\le r_h,\\
   h,&r_h\le s\le1/2
 \end{cases}
       +O(h^2)+O_\rho\!\left(\frac{\ln(n+1)}{n}\right).             \tag{4}
\]
Thus if \(k/n\sim\lambda h\) for fixed \(\lambda>0\), the largest fiber has probability \(\exp[-(f(\lambda)+o(1))nh]\), in the limits of large width at each source and then small \(h\), where
\[
 f(\lambda)=
 \begin{cases}\lambda(1-\ln\lambda),&0<\lambda\le1,\\
 1,&\lambda\ge1.
 \end{cases}
\]
The profile measures the multiplicity of the heaviest **actual** subset sum. The two branches of (4) agree at \(r_h\).

It suffices to treat \(j=k\) by complement symmetry. For \(s\le r_h\), the bound on \(R_k(y)\) gives \(K_{n,k}\ge\ln\binom nk-k\ln(1+1/h)\). For the other direction take the subinterval of length \(m=\lfloor k/r_h\rfloor\le n\), with \(k\ge1\). Its \(k\)-subsets have at most \(\exp(mh+O_\rho(\ln(m+1)))\) endpoints. In \(m\) Bernoulli trials of success probability \(r_h\), the count \(k\) is a mode since \(k<(m+1)r_h<k+1\). Its probability is at least \(1/(m+1)\), so \(\binom mk\ge e^{mh}(e^h-1)^{-k}/(m+1)\). One fiber in the original interval therefore has at least \((e^h-1)^{-k}\exp[-O_\rho(\ln(n+1))]\) members. The resulting upper and lower bounds for \(K_{n,k}\) differ by at most \(k\ln[(1+1/h)(e^h-1)]+O_\rho(\ln(n+1))=O(nh^2)+O_\rho(\ln(n+1))\). At \(k=0\) the assertion is exact. Replace \(\ln\binom nk\) by \(nB(s)+O(\ln(n+1))\).

For \(s\ge r_h\), take independent Bernoulli digits of probability \(s\) and condition on exactly \(k\) sites. This is its binomial mode and costs at most \(\ln(n+1)\) in min-entropy. Since \(s\ge r_h\ge q_0\), the lower bound is \(n(h-4h^2)-\ln(n+1)\); the full endpoint count gives the other inequality.

## Reading the threshold in the prime field

For a finite prime word write \(z_n=\sup\{z\ge0:\max_y\sum_{I:\,\sum_{i\in I}x^i=y} z^{|I|}\le1\}\), and convert this to a probability by \(q_n=z_n/(1+z_n)\). The empty word always contributes one. At a fixed degree-one reduction of a Salem source with \(h<\ln2\), once the prime is sufficiently large for the source, the fibers on the first \(n=\lceil\log_2p\rceil\) powers coincide with the native fibers. Indeed the difference of two binary words has signed coefficients, and every nonzero native difference has nonzero integral norm bounded in absolute value by \(n^{\deg\rho}e^{(n-1)h}<p\) eventually. Thus \(q_n\) converges to (2) as \(p\to\infty\) through such reductions, including those with multiplicative order above \(\sqrt p\). Every finite-width peak and exact-size estimate above transfers as well. For a moving source, equality of the full binary partitions suffices for this finite-width transfer. Convergence to its own infinite-width threshold need not be uniform in the source.

This recovers the logarithmic scale at a small Salem source from the digit experiment with absolute error \(O(h^2)\) after the fixed-source limit. It leaves open the source-uniform positive lower bound on that scale. [Existence of high-order reductions](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#removing-templates-supported-in-a-single-stride)
