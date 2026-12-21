# The entropy deficit and the spectrum of individual bit predictions

For a word of independent fair signs $X=(X_i)_{i<N}$ in a finite list of positions observe

~~~math
      Y=\sum_{i\lt N}\frac{1+X_i}2 v_i,\qquad
      m=\mathbb E[X\mid Y],\qquad P=\mathbb E[mm^{\mathsf T}].
~~~

The $v_i$ can be in any abelian group. Write $Y^{[r]}$ for the sum of $r$ independent copies of $Y$, $U_r=r^{-1/2}\sum_{j=1}^r X^{(j)}$ for the corresponding normalized sum of sign vectors, and set

~~~math
 \begin{aligned}
    P_r&=\mathbb E\left[\mathbb E[U_r\mid Y^{[r]}]
                        \mathbb E[U_r\mid Y^{[r]}]^{\mathsf T}\right],
        & P_1&=P,
    \\ b_r&=\mathsf H(Y^{[r]})/N,
        & a_r&=\mathop{\mathrm{tr}}(P_r)/N .
 \end{aligned}
~~~

Entropy is in nats. All the matrices lie between zero and the identity. Only $P$ and $b_1$ require the ordinary binary partition. In particular the upper bound for $b_t-b_1$ below uses just that partition, even if we do not know the partitions for the larger digit sets.

## A finite spectral inequality

Let $\lambda_1,\ldots,\lambda_N$ be the eigenvalues of $P$. For every $r\ge1$,

~~~math
    \boxed{\displaystyle
        P_r\preceq P\big[I+(r^2-1)(I-P)\big]^{-1}.}                 \tag{1}
~~~

Here $\preceq$ is the positive semidefinite order. For $t\ge2$ it follows that

~~~math
 \boxed{\begin{aligned}
   \frac12\sum_{r=2}^t\frac{a_r}r
       &\le b_t-b_1
       \le (\ln2)\sum_{r=1}^{t-1}\frac{a_r}r
       \le\frac{\ln2}{N}\sum_{i=1}^N K_t(\lambda_i),
   \\ K_t(\lambda)&=\sum_{r=1}^{t-1}
           \frac{\lambda}{r[1+(r^2-1)(1-\lambda)]}.
 \end{aligned}}                                                       \tag{2}
~~~

In particular $K_t(\lambda)\le\lambda\sum_{r<t}1/r$, with the sum starting at one. For $0\le\lambda<1$ we have the bound independent of $t$,

~~~math
             K_t(\lambda)\le \lambda+\frac12\ln\frac1{1-\lambda}.    \tag{3}
~~~

Indeed the decreasing summand integrated from one to infinity gives exactly the logarithmic term. The part of (2) from eigenvalues at most $1-\eta$ therefore costs $O(1+\ln(1/\eta))$ times their normalized sum, for $0<\eta\le1/2$. An eigenvalue one occurs when a real linear combination of the signs is read exactly. The finite cutoff in (2) allows such directions.

### Proof of the matrix bound

Write $m=PX+f(X)$. The linear coefficients are correct because $\mathbb E[mX^{\mathsf T}]=P$. The map $m$ is odd under negating every sign, since the output changes to $\sum_i v_i-Y$. Thus the Walsh expansion of $f$ in the orthonormal products $\prod_{i\in S}X_i$ has degrees at least three. Its covariance is $P-P^2$.

Abbreviate $U=U_r$, $Z=Y^{[r]}$, and form the statistic

~~~math
          G=\mathbb E\left[r^{-1/2}\sum_{j=1}^r m(X^{(j)})
                                             \ \middle|\ U\right]
            =PU+T .
~~~

Here $m(X^{(j)})$ means the posterior computed with the output of the $j$-th word alone. Conditional on $U$ the different coordinates are independent, and any one sign in coordinate $i$ has conditional mean $U_i/\sqrt r$. Consequently the operation defining $G$ sends a Walsh product of degree $s$ to $r^{(1-s)/2}\prod_{i\in S}U_i$. These products of distinct coordinates of $U$ are again orthonormal. Hence

~~~math
       \mathbb E[TU^{\mathsf T}]=0,\qquad
       \mathbb E[TT^{\mathsf T}]\preceq r^{-2}(P-P^2).
~~~

Now $Z$ is determined both by $U$ and by the list of separate outputs. Independence of the words gives $\mathbb E[G\mid Z]=\mathbb E[U\mid Z]$. For any deterministic matrix $A$ we can therefore predict $U$ from $Z$ by first replacing $U$ by $(I-A)U+AG$ without changing its conditional mean. Contraction of conditional expectation gives

~~~math
      P_r\preceq (I-A(I-P))(I-A(I-P))^{\mathsf T}
                              +r^{-2}A(P-P^2)A^{\mathsf T}.
~~~

Take $A=(I-P+r^{-2}P)^{-1}$ and evaluate on each eigenspace to get (1). In particular the argument does not require $P_r$ and $P$ to commute.

### Comparing any two copy counts

In fact for integers $s\ge r\ge1$,

~~~math
      P_s\preceq P_r\big[I+((s/r)^2-1)(I-P_r)\big]^{-1}.             \tag{1a}
~~~

Use $\mathbb E[U_r\mid Y^{[r]}]$ as a function of the first $r$ sign vectors. Its linear part is $P_rU_r$ by symmetry within each site. Compute $G$ by projecting this function onto $U_s$ and multiplying by $\sqrt{s/r}$. As before $\mathbb E[G\mid Y^{[s]}]=\mathbb E[U_s\mid Y^{[s]}]$, since one can add the independent last $s-r$ outputs to the conditioning on the first sum.

At each site the normalized sum of all Walsh products of degree $j$ in the first $r$ signs projects to the corresponding normalized sum for $s$ signs times $\sqrt{\binom rj/\binom sj}$. Indeed conditioning on the count averages over all permutations. These normalized sums have norm one, and their products across sites form an orthonormal basis for functions symmetric at each site. For total degree $k$ the squared multiplier is at most $(r/s)^k$ before the prefactor $\sqrt{s/r}$. Thus $G=P_rU_s+T$ with $T$ orthogonal to the coordinates of $U_s$ and covariance at most $(r/s)^2(P_r-P_r^2)$. The same choice of $A$ with $P_r$ and $(r/s)^2$ in place of $P$ and $r^{-2}$ proves (1a).

### Proof of the information bounds

For a fair sign with posterior mean $z$, the divergence of its posterior from its prior is between $z^2/2$ and $(\ln2)z^2$. This follows by expanding the divergence in even powers with positive coefficients and evaluating the sum of coefficients at one.

Add the $(r+1)$-st word one bit at a time. The entropy increase for a bit equals its information in the sum immediately after adding it. This is at least its information in the final sum and at most its information in a sum of $r$ words containing that bit. For the latter comparison keep $r-1$ old words and complete the new bit to a word with the other positions from the remaining old word. The terms left out are independent noise. By permutation symmetry the posterior of a particular sign in a sum of $s$ words is the corresponding coordinate of $\mathbb E[U_s\mid Y^{[s]}]/\sqrt s$. Thus

~~~math
             \frac{a_{r+1}}{2(r+1)}
                  \le b_{r+1}-b_r\le (\ln2)\frac{a_r}r .             \tag{4}
~~~

Summing and using (1) proves (2).

### The logarithmic term with its coefficient

More precisely,

~~~math
 \boxed{\displaystyle
     b_t-b_1 \le 0.49a_1+\frac12\sum_{r=1}^{t-1}\frac{a_r}r
          \le 0.99a_1+\frac1{4N}\ln\frac1{\det(I-(1-t^{-2})P)}.}    \tag{4a}
~~~

In the upper estimate in (4), the divergence at posterior mean $z$ is at most $z^2/2+(\ln2-1/2)z^4$. At site $i$, $z$ equals the conditional mean of $r^{-1}\sum_j m_i(X^{(j)})$ given the sum of $r$ outputs. Independence, Jensen and $|m_i|\le1$ give

~~~math
     \mathbb E z^4\le
       \frac{\mathbb E m_i^4+3(r-1)(\mathbb E m_i^2)^2}{r^3}
       \le \left(\frac3{r^2}-\frac2{r^3}\right)\mathbb E m_i^2 .
~~~

The total fourth-power coefficient is $(\ln2-1/2)(3\zeta(2)-2\zeta(3))<0.49$ using $\ln2<0.6932$, $\zeta(2)<1.645$ and $\zeta(3)>1.201$ by elementary series bounds. For the last inequality in (4a) integrate the summand in $K_t$ from one to $t$ and add its first value. This gives $\lambda-\tfrac12\ln(1-(1-t^{-2})\lambda)$ even at $\lambda=1$.

## A shortfall on one word controls every position

Take $v_i=\theta^i$ for a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Write $b_r(N),P_r(N),a_r(N)$ when the length needs emphasis. Set

~~~math
 \begin{aligned}
      h_r&=\lim_{N\to\infty}b_r(N)=\inf_N b_r(N),&
      \Delta&=H-h_1,
      \\ A_r&=\lim_{N\to\infty}a_r(N)
               =\inf_{N,i}P_r(N)_{ii}.
 \end{aligned}
~~~

The first limit follows by subadditivity. For the second, the squared prediction norm of any particular coordinate can only decrease on extending either end, by independent addition. Translating all indices preserves the partition. Any fixed window about the coordinate fits inside all longer words except at a bounded number of sites near the ends. This proves the second identity. In particular $A_1$ is a lower bound for the squared prediction norm of **each** bit, even at short lengths.

Use the functions

~~~math
       J(s)=\int_{-1/2}^{1/2}e^{-s x^2}\,dx,\quad
       s_t=\frac{\pi^2t}{e^{2H}-1},\qquad
       E_t=H-\ln\frac{J(s_t)}{J(s_t+\pi^2t)} .
~~~

For every $N$,

~~~math
         H-E_t\le b_t(N)\le H+\frac{d\ln(5tN)}N.                    \tag{5}
~~~

For the upper bound use the [embedding count](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) with the coordinate widths increased by $t$. For the lower bound the collision integral in an integral power basis has factors $\cos^{2t}(\pi v_i^{\mathsf T}z)$ bounded by $`\exp(-t\pi^2\|v_i^{\mathsf T}z\|_{\mathbb R/\mathbb Z}^2)`$. The [truncated Gaussian inequality (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) applies with parameter $t\pi^2$. Each finite charge is at least $H$, since the least norm of a real monic polynomial relation is at least $e^H$ by divisibility by the minimal polynomial, Jensen and Parseval. Shannon entropy dominates collision entropy. This proves (5).

Here $E_t\to0$ by scaling to the standard Gaussian integral. For $s_t\ge4$,

~~~math
              0\le E_t\le\frac{4e^{-s_t/4}}{\sqrt{\pi s_t}} .         \tag{6}
~~~

Indeed $`E_t\le-\ln\mathop{\mathrm{erf}}(\sqrt{s_t}/2)`$ and one can integrate the tail using $1\le2x/\sqrt{s_t}$ there. Thus $h_t\to H$. Passing to the limit in (2) now gives

~~~math
  \boxed{\begin{aligned}
       \frac12\sum_{r\ge2}\frac{A_r}r
               &\le \Delta\le (\ln2)\sum_{r\ge1}\frac{A_r}r,
       \\ A_1&\ge
       \sup_{t\ge2}\frac{(\Delta-E_t)_+}{(\ln2)\sum_{r=1}^{t-1}1/r}.
  \end{aligned}}                                                      \tag{7}
~~~

The series converge since the lower bound also bounds the tail of the upper series. In particular, for $0<H\le1/8$ and $\Delta>0$,

~~~math
                A_1\gg
        \frac{\Delta}{1+\ln(1+H\ln(1/\Delta))}.                       \tag{8}
~~~

Take $t=\lceil 2+C H\ln(1/\Delta)\rceil$ with $C$ sufficiently large in (6), using $e^{2H}-1\le3H$.

One finite measurement suffices to apply (7). We can replace $\Delta$ on the right by $(H-b_1(m))_+$ at any length $m$. Conversely, if $A_1=0$, then $h_1=H$. This argument makes no assertion that $A_1=0$ follows from $h_1=H$.

### Reading a certificate in the prime group

Suppose the labeled ordinary binary partition at length $m$ is preserved by reducing $\theta$ to $y\bmod p$, and $d\le D$. For every $N\le m$ the partition on a prefix is preserved by padding with zeros. Let $S_m(y)$ be the set of ordinary binary sums and $Y_m(y)$ the sum with independent fair bits. Then in (7) one can use the entirely finite lower bound

~~~math
           \Delta\ge
        \left(\frac{\ln |S_m(y)|-\mathsf H(Y_m(y))-D\ln(5m)}m\right)_+ .
                                                                        \tag{9}
~~~

Indeed the same embedding count bounds the log support by $mH+d\ln(5m)$. Also $E_t$ can be bounded from above via (6) using any upper bound for $H$ that still gives $s_t\ge4$. At [equality in the alternating test](an-exact-central-binomial-bound-for-the-alternating-sum-on-one-multiplier.md#how-fast-the-threshold-for-equality-can-move) use the common multiplier, $m=n$, $D=k^2/40$ and $H\le(\ln2)/L$. The calculation needs no preservation of the partitions for sums of several copies. We apply (5) in the algebraic model and transfer only the one-word predictions.

## The prediction symbol and the Abel limit

One can test precisely how much the nearly perfect directions cost in (4a). Put fair independent signs on $\mathbb Z$. For a finite integer interval $J$ let $\mathcal F_J$ record the total on $J$ and the signs off $J$. These fields decrease as $J$ increases. Put

~~~math
  \mathcal G=\bigcap_{n\ge1}\mathcal F_{[-n,n]},\qquad
  M_i=\mathbb E[X_i\mid\mathcal G].
~~~

All fields may be completed. By translation invariance and contraction, $(\mathbb E M_i M_j)_{i,j\in\mathbb Z}$ is a positive contraction on $\ell^2(\mathbb Z)$ commuting with translation. In Fourier coordinates it is multiplication by a measurable $0\le p(z)\le1$ on the circle. Indeed on Laurent polynomials the conjugated operator is multiplication by its value on the constant function, and boundedness gives the same bound on the multiplier. Use Haar probability $dz$. Then

~~~math
       \mu_j=\int p(z)^j\,dz
         =\lim_{N\to\infty}\frac{\mathop{\mathrm{tr}}(P_1(N)^j)}N
                       \quad(j\ge1),\qquad \mu_1=A_1.                \tag{10}
~~~

To see this, the reverse martingale limit gives $\mathbb E M_i^2=A_1$, since signs outside a window are independent of the word. The compression $C_N$ of the bilateral matrix to $[0,N)$ satisfies $C_N\preceq P_1(N)$ by nested conditioning and $`\mathop{\mathrm{tr}}(P_1(N)-C_N)=o(N)`$. Telescoping the powers bounds their trace difference by $j$ times this trace. For $C_N$ the normalized trace formula is immediate for a trigonometric polynomial symbol by omitting the bounded number of boundary sites. Approximate $p$ in $L^2$ by its Fejér means in $[0,1]$. The Hilbert–Schmidt norm of the difference of compressions is at most $\sqrt N$ times the $L^2$ error by Parseval, so telescoping costs at most $j$ times that error in the normalized trace. This proves (10).

For $0\le x<1$ define the Abel sum

~~~math
       \mathcal L(x)=\sum_{j\ge1}\frac{\mu_j}j x^j
               =\int\ln\frac1{1-xp(z)}\,dz .
~~~

At each $x<1$ this is the limit of $N^{-1}\ln\det(I-xP_1(N))^{-1}$ by the absolutely summable majorant $x^j/j$. Thus for every $t\ge2$,

~~~math
 \boxed{\begin{aligned}
     \Delta&\le E_t+0.99 A_1+\tfrac14\mathcal L(1-t^{-2}),
     \\ \Delta&\le 0.99 A_1+\tfrac14\sum_{j\ge1}\frac{\mu_j}j .
 \end{aligned}}                                                      \tag{11}
~~~

The second inequality uses monotone convergence. It matters that $N$ tends to infinity first. For every fixed $N$ the power-basis readings determine at least one linear combination exactly, giving a divergent logarithm at $x=1$.

### A tail estimate from one binary collision

Here is a direct test for convergence, with no regularity hypothesis on $p$. Suppose $R(X)=\sum_{j=0}^{l-1}c_j X^j$ is a nonzero signed relation at $\theta$, with $`c_j\in\{-1,0,1\}`$ and $w$ nonzero coefficients. Such a relation exists whenever $H<\ln2$ by the embedding count. Then almost everywhere

~~~math
                  1-p(z)\ge \frac{2^{1-w}}l |R(z)|^2.                \tag{12}
~~~

To prove it, use any real finitely supported test vector $u$. Tile the line by blocks of length $l$. In each block keep all signs except that on the support of the relation we identify the two sign patterns $c$ and $-c$ restricted to this support. Record exactly which blocks have the identified pair. These data determine every block total. It suffices to coarsen finitely many blocks meeting the support of $u$, revealing everything outside those blocks. The resulting information contains $\mathcal G$ since we can take a larger interval consisting of whole blocks. Given the data, the choices inside the identified pairs are independent fair signs. Each block starting at $i$ therefore contributes $2^{1-w}|\sum_j c_j u_{i+j}|^2$ to the expected conditional variance of $\sum_i u_i X_i$. Summing over blocks lower bounds the expected conditional variance given $\mathcal G$. Average the $l$ offsets and use Parseval. The resulting quadratic form inequality gives (12).

If there are no roots of $R$ on the circle, (12) gives geometric decay of $\mu_j$. Otherwise let $b$ be the largest multiplicity of a circle root. Since the roots are isolated, (12) gives

~~~math
 \begin{aligned}
      |\{z:1-p(z)\le u\}|&\ll_R u^{1/(2b)},
      \\ \mu_j&\ll_R j^{-1/(2b)},&
      \sum_{j>J}\frac{\mu_j}j&\ll_R J^{-1/(2b)} .
 \end{aligned}                                                       \tag{13}
~~~

For the second estimate use $p^j\le\exp(-j(1-p))$ and integrate the first estimate. Conversely $`|\{1-p\le1/j\}|\le4\mu_j`$ for $j\ge2$ by restriction to that set. In particular a power bound for the annulus and the same power bound for the moments are equivalent. One can replace $R$ in the exponent by the gcd of any finite family of signed relations, using the sum of their squared moduli in (12) with a smaller constant. The constants in this argument depend on the relations.

For an upper bound on the full sum that depends only on $H$, see [the one-sided prediction argument](an-upper-bound-for-the-logarithm-of-the-residual-spectrum.md).

## When a fixed depth suffices

Use the [recursive observations](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#one-word-and-the-auxiliary-observations) $W_r$ at length $N$. For $A_1>0$ we have, uniformly in $N$,

~~~math
             \mathsf H(Y\mid W_r)\le N\ln2\,e^{-r A_1/2}.             \tag{14}
~~~

Indeed at each site the direct observations alone give $r$ independent copies conditional on the bit. Their one-copy affinity is at most $1-A_1/2$, and posterior binary entropy is at most $\ln2$ times affinity on average, as shown in the [affinity calculation](avoiding-half-turns-in-a-short-hyperbolic-character.md#reconstruction-on-the-prime-cycle). Sum over the bits. By (5) with $t=1$ the entropy of $Y$ is at least a positive constant times $N$ for fixed $\theta$. Thus every fixed positive fractional accuracy is reached at bounded depth whenever (7) certifies a positive bias. For [units without neutral conjugates](avoiding-half-turns-in-a-short-hyperbolic-character.md#the-product-and-its-consequences) in the small-measure range a character gives a direct lower bound with a degree loss.

Conversely if $A_1=0$, at every fixed $r$ one has

~~~math
            \lim_{N\to\infty}\frac{\mathsf I(Y;W_r)}{\mathsf H(Y)}=0 .
~~~

Here are details of the limiting argument. The information of the single-site observation $O_r(i)$ about its bit tends uniformly to zero as its distance from both ends tends to infinity. This holds at depth zero. For the induction, apply the [increment identity (15)](what-repeated-noisy-observations-can-recover-from-a-slow-word.md#the-induction-on-interior-positions). Omit the site's own side observation and reveal all the bits outside a fixed centered window. As in that identity's proof, both operations upper bound the increment. The new bound is at most the site's information in the window total alone plus the sum of the other window bits' informations in their respective side observations. Indeed adding these observations to the window total costs at most their information about the entire window word, by the chain rule and conditional independence. For each fixed window this extra cost tends to zero by induction. Now let the window grow. Its central information tends to zero by $A_1=0$ and the upper binary divergence bound. This proves the induction. Summing the individual informations on the original independent word bounds $\mathsf I(Y;W_r)$ by $o(N)$.

Consequently the existence of any fixed depth recovering a positive fraction at arbitrarily large lengths is equivalent to $A_1>0$. The proof does not give a degree-independent lower bound for $A_1$ or for $H$.
