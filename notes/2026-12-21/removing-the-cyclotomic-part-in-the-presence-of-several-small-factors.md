# Removing the cyclotomic part in the presence of several small factors

## A divisor that keeps the prescribed power

Use the [degree records and widths in (4)–(6)](a-single-square-root-for-all-coprime-strides.md#choosing-a-width-where-the-excess-and-the-linear-term-agree). Thus $P$ is the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$, with log Mahler measure $`H=H_d<H_{d-1}`$ tending to zero. Write $`H_b`$ for the least positive log measure of such units of degree at most $b$. Assume

~~~math
 H'=H_{\lfloor d(\ln d)^5\rfloor}\sim H,\qquad
      T=nH,\qquad d=o(T),\qquad n=O(d(\ln d)^4),\qquad m\asymp n .
~~~

Every positive power of $\alpha$ has degree $d$. Indeed a drop gives a nontorsion unit of smaller degree and log measure at most $H$ by the relative norm. Write $`P_j`$ for the minimal polynomial of $\alpha^j$, taking $j\ge1$ fixed.

For a monic integer polynomial $F$ of unit constant coefficient write $`h_F=\ln M(F)`$ and let $`E_F=E_F(m)`$ denote the log volume of the coefficient vectors of its first $m$ shifts minus $`mh_F`$. Use $`E_1=0`$.

**Lemma.** Let $`A=P_j B`$ be monic integral of unit constant coefficient, with

~~~math
       \deg A=o(T),\qquad E_A=O(T),\qquad h_A\le c_0 H
~~~

for a fixed constant $`c_0`$. There exists a monic divisor $`D=P_j C`$ of $A$ containing no cyclotomic factor, with

~~~math
 \boxed{\displaystyle
        h_D\le h_A,\qquad E_D\le E_A+o(T),\qquad
        E_C\le2E_A+2E_{P_j}+o(T).}                                    \tag{1}
~~~

One may keep **every** copy of $`P_j`$ in $A$. We allow repetitions of all other factors as well. Some further nontorsion factors may be removed in choosing $D$. In particular, the conclusion does not claim that keeping all of them has the same cost.

For the indicated record widths $`E_{P_j}=O(T)`$ follows from [the angular comparison (6), (9)](a-single-square-root-for-all-coprime-strides.md#the-angular-part-gives-the-entire-excess-at-this-width) and the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Only the last bound on $`E_C`$ will use this fact, and we give an argument also when it is not assumed.

## The circle estimates and the order of limits

We use a finite list of auxiliary primes, fixed before passing along the records. Constants in little-oh errors may depend on that list. The leading bounds needed for the subsequent averaging will be independent of the primes and the length of the list.

Here are the [scalar product estimates (10)–(12)](../2026-12-19/the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess) at this scale. For a finite list with degrees $o(T)$, log measures $O(1)$ and excesses $O(T)$, the optimizing densities $`v_F`$ have the real scalar product

~~~math
    \langle v,w\rangle=\sum_{k\ge1}
          \frac{\Re(\widehat v(k)\overline{\widehat w(k)})}{k}.
~~~

Constants are ignored. Use $`v_1=0`$. Write $F^{[q]}$ for the polynomial obtained by raising the roots of $F$ to the $`q`$th power with **summed** multiplicities. For fixed $q$,

~~~math
 \begin{aligned}
   \|v_F\|^2&=2E_F+o(T),&
   v_{FG}&=v_F+v_G+o(\sqrt T),
   \\ v_{F^{[q]}}&=\pi_q v_F+o(\sqrt T),&
   v_{F(X^q)}&=\pi_q^*v_F+o(\sqrt T).
 \end{aligned}                                                       \tag{2}
~~~

Here $`\pi_q`$ pushes a density forward by multiplication by $q$ in turns, taking its $`k`$th Fourier coefficient from the original $`qk`$th. Its adjoint is $`\pi_q^*v(x)=qv(qx)`$, and $`q^{-1}\pi_q^*\pi_q`$ is orthogonal projection onto frequencies divisible by $q$. Coprime monic integral polynomials on the list satisfy

~~~math
                        \langle v_F,v_G\rangle\le o(T).              \tag{3}
~~~

For clarity, the input to (2) is the circle formula for the sum $`\mu_F`$ of the Poisson probabilities of the folded roots, with atoms at boundary roots. With $`V(x)=-\ln|1-e^{2\pi\mathrm i x}|`$ it gives
$`V*(\mu_F-v_F)=h-\bar h`$ for a nonnegative obstacle $h$ and $m\bar h=o(T)$, since $\ln(m/\deg F)\to\infty$ for nonconstant polynomials. The contribution of this difference against any density of sup norm $O(m)$ is $o(T)$. The three vector identities in (2) are exact for the root measures. Testing the vector errors against their own terms therefore gives the indicated errors in norm. This works for the fixed pushforwards and adjoints since the optimizing densities have cap $m+\deg F$. The sign (3) follows from the nonzero integral resultant and the width comparison in the cited proof.

We recall also the [signed combination and coprime quotient estimates (2)–(4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). Write $`f_F=\ln|F(e^{2\pi\mathrm i x})|-h_F`$. If $U,W$ are coprime monic integral polynomials of degree $o(T)$ and bounded log measure, and $`f_U-f_W`$ is a sum or difference of a bounded number of such functions of excess $O(T)$, then $`E_U+E_W=O(T)`$. The leading constant depends only on the number of terms and the leading excess bounds, since the products of degrees and log measures in the estimate are $o(T)$. The case $W=1$ gives the same bound for a single polynomial obtained by a signed combination. These observations justify the required bounds on products and polynomial quotients before using (2).

## The layers outside a full substitution

Fix an integer $`s>2c_0+2`$. Every nontorsion irreducible factor $R$ of $A$ has $`h_R\ge H'`$ for all sufficiently late records, by the degree hypothesis. Counting repetitions there are fewer than $s$ such factors. For a prime $q>2s+2$ call $R$ a full substitution at $q$ if $`R(X)=R_0(X^q)`$. For a root $\beta$ of $R$ let $e=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$. All fibers of the $`q`$th power map on the conjugates have size $e$. The case $e=q$ gives exactly a full substitution, by comparing $R$ with the minimal polynomial of $\beta^q$ evaluated at $X^q$.

When $`e<q`$, let $u$ be the relative norm of $\beta$ down to $\mathbb Q(\beta^q)$. Then $u^q=(\beta^q)^e$. Taking $a,b\in\mathbb Z$ with $ae+bq=1$ shows that $\gamma=u^a(\beta^q)^b$ satisfies $\gamma^q=\beta^q$ in that smaller field. The field generated by $\gamma$ is exactly $\mathbb Q(\beta^q)$. The number $\gamma$ is a unit and its log measure is $`h_R/e`$, since its absolute logarithmic height equals that of $\beta$. Thus $`e\le h_R/H'`$. Summing over all factors which are not full substitutions gives a total of at most $`h_A/H'<s`$, even with repetitions.

Let $`D_q`$ consist of all nontorsion factors of $A$ which are not full substitutions at $q$, with all their multiplicities. In particular $`P_j`$ and all its copies survive, since $\alpha^{jq}$ still has degree $d$. The images under $`q`$th powers of the other nontorsion roots are disjoint from those of $`D_q`$. Indeed a full substitution already contains all $q$ preimages of each of its powered roots.

Let $`G_1,\ldots,G_q`$ be the powered layers of $A$. At $y\ne0$ use the $`i`$th largest multiplicity in $A$ among the $q$ preimages of $y$ as multiplicity in $`G_i`$. These polynomials have integral coefficients by Galois invariance. All layers $`G_{s+1},\ldots,G_{q-1}`$ agree. Denote their common value by $`J_q`$. The nonfull nontorsion part contributes nothing to these layers by the fiber count. A full substitution $`R_0(X^q)`$ contributes $`R_0`$ to every layer. For a primitive $`r`$th root $y$, at least $q-1$ preimages have order $qr$, giving agreement in all interior layers.

The [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) applied at block width $2m$ and the width comparison give

~~~math
  \sum_{i=1}^q E_{G_i}\le E_A(2qm)+q(\deg A)h_A=E_A+o_q(T).
                                                                         \tag{4}
~~~

In particular $`(q-s-1)E_{J_q}\le E_A+o_q(T)`$ and $`E_{J_q(X^q)}\le q E_{J_q}`$ by splitting shifts into orthogonal residue classes. The latter excess is therefore at most $`2E_A+o_q(T)`$.

## A cancellation yielding bounded excess

The following rational polynomial identity separates the desired divisor from the cyclotomic and full substitution parts.

~~~math
 \frac{D_q(X)}{D_q^{[q]}(X)}
     =\frac{A(X)J_q(X)^{s+1}}
             {G_1(X)\cdots G_s(X)G_q(X)J_q(X^q)} .                  \tag{5}
~~~

For a root in the nonfull nontorsion part, the first $s$ layers account for its entire pushed multiplicity. A full substitution contributes equally in all $s+1$ indicated layers, and its own multiplicity is canceled by $`J_q(X^q)`$.

For the cyclotomic part write $`a_r`$ for its multiplicity at primitive $`r`$th roots. At a primitive $`r`$th root with $q\nmid r$ the preimage multiplicities are one $`a_r`$ and $q-1$ copies of $`a_{qr}`$. Thus the sum of the first $s$ and the last layer multiplicities is $`a_r+s a_{qr}`$ regardless of their ordering. Here $`J_q(X^q)`$ has multiplicity $`a_{qr}`$. For $q\mid r$ all preimage multiplicities are $`a_{qr}`$ and $`J_q(X^q)`$ has multiplicity $`a_r`$. In both cases the net multiplicity on the right of (5) is zero. This verifies the identity including all repetitions.

For a nontorsion irreducible factor $R$ write $`\lambda_R=h_R/\deg R`$ for the absolute logarithmic height of each root. From a finite list of auxiliary primes discard those satisfying $`q\lambda_R=\lambda_{R'}`$ for two nontorsion factors of $A$. This costs at most $s^2$ primes. Then $`D_q,D_q^{[q]}`$ are coprime. By (4), (5) and the coprime quotient estimate,

~~~math
                 E_{D_q}+E_{D_q^{[q]}}\le C_1 T+o_q(T)              \tag{6}
~~~

with $`C_1`$ independent of $q$. Indeed (5) uses only a bounded number of signed terms depending on $s$. For fixed $q$ all degrees are $o(T)$ and all log measures are $`O_q(H)`$, so the degree and measure errors are $`o_q(T)`$. The bound on $`E_{D_q^{[q]}}`$ in (6) keeps summed multiplicities and has no factor growing with $q$.

## Many primes retaining the same divisor

Fix $t\ge1$ and $Q>2s+2$. Start with a finite list $\mathcal L$ of primes at least $Q$, long enough in terms of $s,t$. After the preceding deletion we can keep $t$ primes with the same $`D_q=D`$ and with $D^{[q]}$ pairwise coprime across them. Indeed at most $2^s$ different subproducts occur. In any class with common divisor, a prime $q$ can conflict with at most $s^2$ other primes $r$ by $`q\lambda_R=r\lambda_{R'}`$. A greedy choice therefore works, for instance from an initial list of $s^2+2^s t(s^2+1)$ primes. These choices may vary with the record. All little-oh estimates are simultaneous on the fixed initial list.

Put $U=A/D$. It consists of the cyclotomic part and the full substitutions at each retained prime. In particular $D,U$ are coprime. Equation (6) and the signed combination estimate give $`E_U\le C_2 T+o_{\mathcal L}(T)`$ with $`C_2`$ independent of the list. For every retained $q$,

~~~math
                U(X)\mid U(X^q)J_q(X^q).
~~~

The full substitutions are supplied by $`J_q(X^q)`$. At a primitive $`r`$th root with $q\mid r$ the latter supplies multiplicity $`a_r`$ as above, and when $q\nmid r$ the factor $U(X^q)$ supplies that multiplicity. The quotient $`W_q=U(X^q)J_q(X^q)/U(X)`$ is coprime to $D$. Indeed $`J_q(X^q)`$ has only the full substitutions as its nontorsion part. A root of $D$ in $U(X^q)$ would give a discarded height equality.

All polynomials in this quotient have degree $o(T)$ and bounded log measure for fixed $q$. They have excess $`O_q(T)`$ by orthogonal residue classes and the signed combination estimate. Apply (2)–(3) to $`D,W_q`$ and move the adjoints to the first argument to get

~~~math
 \langle v_D,v_U\rangle\ge
       \langle v_{D^{[q]}},v_U\rangle+
       \langle v_{D^{[q]}},v_{J_q}\rangle-o_{\mathcal L}(T).          \tag{7}
~~~

The second term on the right has magnitude at most $`O(T/\sqrt Q)+o_{\mathcal L}(T)`$ by (4) and (6). For the first term use pairwise coprimality, (3) and (6) to obtain

~~~math
          \left\|\frac1t\sum_q v_{D^{[q]}}\right\|^2
                        \le 2C_1 T/t+o_{\mathcal L}(T).
~~~

Averaging (7) and applying Cauchy–Schwarz gives

~~~math
  \langle v_D,v_U\rangle
        \ge -O\big((t^{-1/2}+Q^{-1/2})T\big)-o_{\mathcal L}(T).
~~~

The leading constant is independent of $Q,t$. Since $A=DU$, (2) now gives the same lower bound for $`E_A-E_D-E_U`$. Also $`E_U\ge0`$ by Jensen on the successive orthogonal residuals.

At each record choose a divisor of smallest excess among the subproducts of the nontorsion part containing every copy of $`P_j`$. Its excess is at most that of the divisor just constructed for every fixed initial list. Taking the upper limit of $`(E_D-E_A)/T`$ for this minimizing choice and then letting $Q,t$ tend to infinity proves $`E_D\le E_A+o(T)`$. Divisibility gives $`h_D\le h_A`$.

Finally $`C=D/P_j`$ has $`E_C=O(T)`$ by the signed combination estimate when $`E_{P_j}=O(T)`$. From (2) and $`\|x-y\|^2\le2\|x\|^2+2\|y\|^2`$ we get $`E_C\le2E_D+2E_{P_j}+o(T)`$, even if $`P_j\mid C`$. This also suffices without an a priori bound on $`E_{P_j}/T`$. On a subsequence where this ratio tends to infinity, use the same signed combination estimate and (2) at the larger error scale $`E_{P_j}`$. The degree condition and the diverging log width-to-degree ratio still hold. Then $`E_D=o(E_{P_j})`$ gives $`E_C=(1+o(1))E_{P_j}`$, already below $`2E_{P_j}`$. This proves (1).
