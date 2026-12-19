# Recovering a power substitution from two match series

Two tests in the **same field** determine the relation between their lifting polynomials, the common exponential growth rate to second order, and a restriction on how much of that rate can come from one conjugate. The tests themselves use only counts of subsets.

## A pair of multipliers

Use the [long discrepancy](the-low-degree-lift-for-a-long-binomial-comparison.md#the-finite-hypothesis-and-the-inverse-theorem) $\mathcal E_k$ with the [integer match counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question). Thus $n$ is the bit length of the odd prime $p$, $N=n+1$, $M=\lfloor p/n^{\lceil\log_2 n\rceil}\rfloor$ and $\mathcal E_k(p,w)=\sum_{j=1}^M |J_w(j)-T_k(j)|$. Put

~~~math
         m=2^{\lceil 2\log_2 k\rceil},\qquad x=y^m .
~~~

Suppose $k\to\infty$, $n\ge k^8$, both multipliers have order at least $n$ and

~~~math
                        \mathcal E_k(p,y)+\mathcal E_k(p,x)=o(k).     \tag{1}
~~~

**Theorem.** The lifts $\alpha,\beta$ of $y,x$ in the [inverse theorem](the-low-degree-lift-for-a-long-binomial-comparison.md) can be chosen so that $\beta=\alpha^m$. Their monic minimal polynomials and log Mahler measures satisfy

~~~math
   \boxed{\begin{gathered}
            P_\alpha(X)=P_\beta(X^m),\qquad
            H=\ln M(\alpha)=\ln M(\beta),
            \\ \left|H-\frac1k\right|\ll\frac{1+\mathcal E_k(p,y)}{k^2}.
   \end{gathered}}                                                    \tag{2}
~~~

Consequently for each $l\le N$ the binary sums on $l$ powers of $y$ are equal precisely when their restrictions to each residue class of positions modulo $m$ agree in base $x$. In particular if $l=am+r$, $0\le r<m$, then

~~~math
       |B_l(y)|=|B_a(x)|^{m-r}|B_{a+1}(x)|^r .                       \tag{3}
~~~

Both normalized log counts at length $n$ equal $H+O(k^{-4})$ by the inverse theorem, since deleting one position changes the log support by at most $\ln 2$. The compressed lift $\beta$ must itself satisfy

~~~math
               \max_{\beta'\text{ conjugate of }\beta}
                         \ln|\beta'|=o(H).                            \tag{4}
~~~

Thus the number of conjugates outside the unit circle must tend to infinity even **after** removing the prescribed substitution.

## Why the power equation lifts exactly

Write $d_\alpha,d_\beta$ for the two degrees, both $O((\ln n)^2)$ by the inverse theorem. Start with any lifts given there. The norm of $P_\beta(\alpha^m)$ is divisible by $p$ since reduction of $\alpha$ to $y$ makes the value zero. If nonzero, the product over the two sets of conjugates gives a log absolute norm at most

~~~math
          d_\alpha d_\beta\ln2+
                 m d_\beta\ln M(\alpha)+d_\alpha\ln M(\beta)=o(n)
~~~

using $m\le2k^2$, $n\ge k^8$ and $\ln M(\alpha),\ln M(\beta)\ll1/k$. This is impossible. Replace $\beta$ by the conjugate $\alpha^m$ and use the induced reduction.

The field degree $t=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]$ is a power of two at most $m$ by the successive squarings. Counting embeddings gives

~~~math
                \frac{\ln M(\beta)}{\ln M(\alpha)}=\frac m t .
~~~

The ratio is at most $\sqrt5/2+o(1)<2$ by the inverse theorem. Thus $t=m$, giving the polynomial identity by degree and the equality of log measures. Independence of the first $m$ powers over $\mathbb Q(\beta)$ and the norm test for both lifts give (3), including each fiber of the sum map. This part already works for any power of two from $2$ to $2k^2$.
## Determining the common scale

Write $G(u)=2\Phi(-\sqrt u)$ as in the inverse theorem. We show

~~~math
              \sum_{j=1}^{2k}|J_y(j)-G(jH)|\ll1.                    \tag{5}
~~~

Take the signed digits in descending order of powers and condition on a return of length $N$. The $m$ classes are independent returns in base $\beta$ by the polynomial identity. Their lengths $l$ are $\lfloor N/m\rfloor$ or $\lceil N/m\rceil$. The [box estimate](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) gives log return cost per digit at most $H+d_\beta\ln(10l)/l\le H+H^4$ at either length since $d_\beta\ll(\ln n)^2$ and $n\ge k^8$.

Apply the [cut calculation (4)](a-square-root-test-for-matches-at-every-large-block-length.md#what-a-cut-sees). Discard the first $2k$ residues in each of the two intervals of equal length, or the whole interval if shorter. The discarded cut weight is $O(k/m)$. On every remaining cut the joint law for the first $j$ displacements is

~~~math
                          \nu_s\otimes\mu_s^{\otimes(j-1)}
                     \qquad(1\le j\le 2k).
~~~

Here $\mu_s$ is the full partial state law at phase $s$ of a return of length $l$, and $\nu_s$ conditions its most recent digit to be zero. Addition of each power corresponds to translation by one in its own factor by the norm test. Unused factors cancel. Each retained residue supplies a complete list of phases, weighted proportionally to the probability of a zero digit at the phase. Write $\mathbb E$ for the average over these retained cuts with weights renormalized.

For the full law at a phase put $f=\sqrt{\mu_s}$ and $g(z)=f(z+1)$, and let

~~~math
             a_s=1-\langle f,g\rangle,\qquad
             Q_s=\sum_{f+g>0}\frac{(g-f)^4}{(g+f)^2}.
~~~

We use the [phase bounds (7)](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#one-prime-for-all-lengths-through-n) and the [clock density estimate](a-second-difference-bound-at-the-minimum-match-count.md#one-class-including-the-clock) on each length. They give

~~~math
 \begin{aligned}
       \mathbb E\|\nu_s-\mu_s\|_1&\ll H,\qquad
       \mathbb E Q_s\ll H^2,
       \\ \mathbb E(\sqrt{a_s}-\sqrt H)^2&\ll H^2,\qquad
       \mathbb E a_s=H+O(H^2).
 \end{aligned}                                                        \tag{6}
~~~

For the first estimate the clock density differs from one by $O(H)$ in first norm, so the phase marginals also differ by $O(H)$ and one can condition at the same phase by the triangle inequality. For the last assertion the average absolute change in energy on replacing $\mu_s$ by $\nu_s$ is $O(H^2)$ by the cited phase bounds. The average omitted energy at each length, with the exact zero-digit weights, is $H+O(H^2)$ by the [translation expansion (2)](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-test-on-the-counts). All these estimates apply to the returns on the order.

Replacing the first factor by $\mu_s$ changes the expected mass in common by $O(H)$ at each $j$, using (6) and the Lipschitz inequality for the minimum. The total cost including discarded cuts is $O(kH+k^2/m)=O(1)$. For $j$ full copies let $P_j(s)$ be the expected mass in common after independent binary differences. On the good phases $H/2\le a_s\le2H$ the [summable product estimate (6)](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#a-summable-upper-estimate-for-a-product) gives

~~~math
       \sum_{j\ge1}|P_j(s)-G(ja_s)|\ll Q_s/H^2.
~~~

The complementary phases have probability $O(H)$ and contribute $O(1)$ through $2k$. Their total energy is $O(H^2)$ by (6). On good phases the second moment of $a_s-H$ is $O(H^3)$ and its signed first moment is $O(H^2)$, both with the good-phase indicator. Taylor expand $G(ja_s)$ at $a_s=H$ **before** taking absolute values of the averages. For $r=1,2$ the sum over $j\le2k$ of the supremum of $|\partial_a^r G(ja)|$ on this interval is $O(H^{-1-r})$, by $G'(v)=-e^{-v/2}/\sqrt{2\pi v}$ and $kH\asymp1$. Thus the first and second order costs are both bounded. This proves (5).

By the [binomial approximation](an-integer-test-against-one-row-of-pascals-triangle.md#from-the-binomial-row-to-the-normal-tail) we now have

~~~math
      k^2 |H-1/k|\ll\sum_{j=k}^{2k}|G(jH)-G(j/k)|
                           \ll 1+\mathcal E_k(p,y).
~~~

The first inequality uses the positive minimum of $|G'|$ on a fixed compact subinterval of $(0,\infty)$ containing both arguments. This proves (2).

## How the expanding conjugates must share the measure

Use (7) of the [inverse theorem](the-low-degree-lift-for-a-long-binomial-comparison.md#reading-the-scale-back-from-the-profile) for the multiplier $x$. Set $j=\lfloor uk\rfloor$ at a sufficiently small **fixed** $u>0$. Then $v=jH\to u$ by (2), and $\mathbb E G(X)\to G(u)$ by (1). Write $r_i$ for the negative logs of the singular values of the contraction $A^j$ in that formula, $V=\sum_i r_i^2$ and $\mu=\mathbb E X$. We have

~~~math
       0\le\mu-v\ll vV,\qquad
       \sigma^2=\mathop{\mathrm{Var}} X
                     =\mathop{\mathrm{tr}}(K^2)/8\ge V/2 .
~~~

The first bound follows from $\sinh(2r)/2-r=O(r^3)$ for $0\le r\le v$. For the second, one positive semidefinite summand of $K$ has eigenvalues $e^{2r_i}-1\ge2r_i$, and the trace of the product of the summands is nonnegative.

Diagonalizing shows $\mathbb E(X-\mu)^4\le15\sigma^4$ by expanding independent centered normal squares. Fix a large absolute $R$. Since $\mu\le2v$, Markov and Cauchy–Schwarz give

~~~math
       \mathbb E[(X-\mu)^2\mathbf1_{X>Rv}]
                          \le\sqrt{30/R}\,\sigma^2\le\sigma^2/2 .
~~~

The tangent remainder for $G$ at $\mu$ is nonnegative everywhere. On $(0,Rv]$ we have $G''(z)\gg_R v^{-3/2}$ for sufficiently small $v$. Therefore

~~~math
 \begin{aligned}
       \mathbb E G(X)&\ge G(\mu)+c_R v^{-3/2} V
               \\ &\ge G(v)+(c_R v^{-3/2}-C\sqrt v)V ,
 \end{aligned}
~~~

using $|G'(v)|\ll v^{-1/2}$. Choose $u$ small enough that the coefficient stays positive and bounded away from zero. We obtain $V\to0$.

Thus $`\ln\|A^{-j}\|=\max r_i\to0`$. This conclusion holds at every $j=\lfloor u' k\rfloor$ with fixed $u'>0$, by splitting the power into boundedly many pieces of length at most $\lfloor uk\rfloor$ and using that $A$ is a contraction. Also $\sum r_i^2\le(\max r_i)jH\to0$ at those lengths. Finally $A^{-1}$ in [expanding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) has the expanding conjugates as eigenvalues. Bounding their powers by $`\|A^{-j}\|`$ proves (4).

## A finite exclusion that would suffice

For arbitrarily large $k$, prove that at arbitrarily large bit lengths $n$ only $o(2^n/n)$ primes admit a pair $y,x=y^m$ of orders at least $n$ with

~~~math
                    \mathcal E_k(p,y)+\mathcal E_k(p,x)
                                      \le\lfloor\sqrt k\rfloor .      \tag{7}
~~~

The little-oh is along the chosen bit lengths at fixed $k$. Uniform exponential growth implies this by the [linear discrepancy bound](an-integer-test-against-one-row-of-pascals-triangle.md#why-the-question-suffices) at $y$ alone.

Conversely, suppose growth fails. Use the [choice of an indivisible unit and a power](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#choosing-a-unit-that-allows-all-the-prescribed-powers) with modulus $m$. It gives $\gamma^A$ of log measure $H=1/k+O(1/k^2)$ with $A\equiv1\bmod m$, and irreducibility of $X^r-\gamma^A$ over $\mathbb Q(\gamma)$ for every $r$ coprime to $A$. Choose a fixed prime $q$ not dividing $A$ large enough that $2k^3/q\le H^3/(2k^3+1)$. Take $\alpha^{mq}=\gamma^A$ and $\beta=\alpha^m$. They have extension degrees $mq,q$ over $\mathbb Q(\gamma)$. At every sufficiently large prime admitting a reduction of $\alpha$, both reduce with the prescribed power equation and the norm tests hold. By the [whole series proof](the-entire-match-series-in-one-prime-field.md#combining-the-estimates-at-one-fixed-prime) the centered discrepancies are bounded absolutely for both and $pb\le(\ln p)^{C_k}$ at both, since the degrees are now fixed at each $k$. Thus $Mb=o(1)$ at each as $n\to\infty$ for fixed $k$. The [prime ideal count](a-positive-proportion-of-root-degrees-in-the-same-prime-field.md#a-common-set-of-primes) in the fixed field $\mathbb Q(\alpha)$ gives at least $c_k 2^n/n$ such primes at every sufficiently large bit length with $c_k>0$. This contradicts the proposed exclusion for all large $k$.

Hence (7) with this sparsity requirement is an equivalent open test. The exact split in (3) and the restriction in (4) show what the two profiles would force in an exceptional sequence.
