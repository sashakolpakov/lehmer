# Mixing the square and cube with the original binary word

Take an odd prime $p$, put $n=\lceil\log_2 p\rceil$ and let $x$ have order at least $n$ modulo $p$. For **one** random polynomial

~~~math
             F(T)=\sum_{0\le i\lt n} B_i T^i
~~~

with independent fair bits write $`Y_q=|\mathrm{supp}\,F(x^q)|`$, $S=\ln Y_1$, $a=S/n$ in nats. Let $H_n$ be the least positive log Mahler measure of a unit of degree at most $n$. Assume

~~~math
                  a\le 3H_n/2,\qquad a \text{ sufficiently small}.
                                                                         \tag{1}
~~~

Use the square deficit and its error factor

~~~math
   R=2S-\ln Y_2,\quad L=\ln(1/a),\quad W=\ln(2S/R),\qquad
   \rho=\frac R S\left(1+\ln(1+W)+\frac WL\right).
~~~

Here $R$ is bounded below by a positive absolute constant by the [prefix estimate](derivative-upper-bounds-from-ordinary-sums-and-their-square.md#using-two-widths).

**Theorem.** Take $m=2$ or $3$. For $m=2$ suppose $Y_2^2>Y_1^3$. For $m=3$ suppose $Y_3>Y_1^2$. Given arbitrary $c_q\in\mathbb F_p$ for $1\le q<m$, form

~~~math
      f(X)=X^m+\sum_{1\le q\lt m} c_q X^q,\qquad
      Z=\sum_{i\lt n} B_i f(x^i)
       =F(x^m)+\sum_{1\le q\lt m} c_q F(x^q).
~~~

For a finite random variable $V$ write $A(V)=-\ln\max_z\Pr(V=z)$. Let $D_f(r)$ denote the negative log proportion of $\xi\in\mathbb F_p$ satisfying
$`\|\xi f(x^i)/p\|_{\mathbb R/\mathbb Z}\le r`$ at **every** $0\le i\lt n$. Then

~~~math
 \boxed{\displaystyle
       \min\{A(Z),D_f(\sqrt{R/n})\}
                 \ge mS-C S(\rho+e^{-c/a}).}                            \tag{2}
~~~

Consequently if $a\to0$ and $R/S\to0$, the leading lower bound is $(m-o(1))S$, even when the coefficients are chosen after seeing the prime and multiplier. For example no sum $F(x^2)+c_1 F(x)$ can have a log support smaller than $(2-o(1))S$.

If the $c_q$ are reductions of integer polynomials in $x$ of degrees at most $R/a$ and coefficient one-norm at most a fixed $K$, then

~~~math
          \ln|\mathrm{supp}\, Z|\le mS+O_K(R),\qquad
          D_f(\sqrt{R/n})\le mS+O_K(\rho S).                            \tag{3}
~~~

In particular both bounds in (2) have the sharp leading coefficient for fixed integer coefficients when $a\to0$ and $R/S\to0$ under the respective hypotheses. The proof gives a joint estimate for arbitrary lists of small strides, with an extra argument to handle the different power fields in a single Gaussian estimate.

## A joint estimate on the same bits

Use the [single marked unit and comparison (4)–(6)](one-possible-intermediate-loss-under-repeated-squaring.md#a-comparison-at-every-prime-and-every-small-stride). Under (1) there is a nontorsion unit $\alpha$ of degree at most $n$ reducing to $x$. Put

~~~math
 H=\ln M(\alpha),\quad e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],
 \quad h_q=\ln M(\alpha^q)=qH/e_q,\qquad H_n\le H\le(1+o(1))a .
~~~

Write $a_q=(\ln Y_q)/n$. The comparison gives

~~~math
       a_q\le(q/e_q)(a+\epsilon(a)),\qquad
       \epsilon(v)=C\exp(-c\ln(1/v)/v).
                                                                         \tag{4}
~~~

Each class at $x^q$ splits into at most $\exp(n\epsilon(a_q))$ classes at $\alpha^q$. The same choice of $\alpha$ works for every $q$ with $qa\le c_0$, for an absolute $c_0>0$.

For a nonempty list $I$ of distinct positive indices write

~~~math
      V_I=(F(x^q))_{q\in I},\quad h=\sum_{q\in I}h_q,\quad
      M=\max I,\qquad \lambda=M\max_{q\in I} e_q .
~~~

For $Ma\le c_0$ we have

~~~math
 \boxed{\begin{aligned}
     \frac{A(V_I)}n&\ge c\min(1,h),
     \\ h(1-Ce^{-c/(\lambda h)})
        &\le \frac{A(V_I)}n\le\frac{\ln|\mathrm{supp}\,V_I|}n
             \le(a+\epsilon(a))\sum_{q\in I}\frac q{e_q}.
 \end{aligned}}                                                         \tag{5}
~~~

If no two distinct conjugates of $\alpha$ have torsion quotient one may take $\lambda=1$ for every list. All constants are absolute. In particular when $e_q=1$ for $1\le q\le\lfloor1/\sqrt a\rfloor$, taking those powers gives a joint negative log peak $\gg n$ at the original prime. This conclusion concerns the vector of readings.

The last bound in (5) is immediate from (4). The modular joint peak is at most the peak for $(F(\alpha^q))_{q\in I}$ times

~~~math
             \exp\left(n\sum_{q\in I}\epsilon(a_q)\right).
~~~

Indeed the individual class splitting bounds multiply even though the words are shared. By (1) and (4), $a_q\le2h_q$ for sufficiently small $a$. If $h$ is sufficiently small, the sum of errors is $O(h e^{-c/h})$, by bounding each error by $C h_q e^{-c/h}$. It therefore suffices to prove the native lower bounds for small $h$. If $h$ exceeds a fixed small threshold, choose a sublist whose sum lies between half the threshold and the threshold. This is possible after reducing $c_0$, since $h_q\le2Ma$. A joint peak cannot increase on including more readings.

## Different power fields in one Gaussian integral

We prove the native lower bounds for $\gamma_q=\alpha^q$. Fix a positive integer $r$. Choose $k=rb$ with

~~~math
       b=M e_k,\qquad e_k=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)].
~~~

Start at $k=rM$ and iterate $k\mapsto rM e_k$. Each value divides its successor by nesting of fields, and the values are bounded by $rM\deg\alpha$. When no distinct conjugates have torsion quotient take $b=1$, $k=r$ instead. In either case set

~~~math
   g_q=[\mathbb Q(\gamma_q):\mathbb Q(\gamma_q^k)]=e_{qk}/e_q .
~~~

Then

~~~math
                  1\le g_q\le b,\qquad b/g_q\le\lambda .                \tag{6}
~~~

Indeed $e_k\le e_{qk}\le q e_k$, and in the no-torsion-quotient case all indices are one.

Let $P_q$ denote the minimal polynomial of $\gamma_q^k$. These polynomials are pairwise distinct because the absolute logarithmic heights of the roots are the distinct numbers $qkH/\deg\alpha$. Put

~~~math
        l_j=\sum_{q\in I:\ g_q>j}\ln M(P_q)
            =\sum_{q\in I:\ g_q>j}\frac{k h_q}{g_q}
                            \qquad(0\le j\lt b).
~~~

This is a decreasing sequence in the weak sense, with sum $kh$ and maximum at most $r\lambda h$.

Use Haar probability on the character group of the additive group generated by the vectors $(\gamma_q^i)_{q\in I}$ for $0\le i\lt n$. Fourier inversion bounds the peak by the integral of the product of the absolute binary characteristic functions. Divide the sites by residue modulo $k$ and group the residues into the $r$ consecutive blocks of size $b$. Apply Hölder with exponent $r$ to the block products. Within a block, bound each $`r`$th power of the absolute binary characteristic function by the characteristic function of the integer Gaussian with parameter $\sigma=\sqrt r/2$ and probabilities proportional to $e^{-v^2/(2\sigma^2)}$. This is the [Gaussian majorant in the native estimate](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor), using $\cos(\pi y)$ in absolute value. The resulting integral for that block is the probability of a joint zero for independent Gaussian coefficients.

In a block with first residue $s$, let $W_j$ have those Gaussian coefficients in the progression $s+j$ modulo $k$, starting with the constant term, and let $m_j$ be its length. Empty progressions are allowed. The condition for a joint zero, after removing the common nonzero factors $\gamma_q^s$, is

~~~math
               \sum_{j=0}^{b-1}\gamma_q^j W_j(\gamma_q^k)=0
                                      \qquad(q\in I).                    \tag{7}
~~~

Reveal the polynomials in descending order of $j$. For $j<g_q$, the coefficient of $\gamma_q^j$ in the power basis over $\mathbb Q(\gamma_q^k)$ requires **one specified value** of $W_j(\gamma_q^k)$, given the polynomials already revealed. Terms with smaller exponent cannot alter this coefficient, while every power of exponent at least $g_q$ is already known. Thus $W_j$ must lie in at most one coset of the multiples of

~~~math
                        \prod_{q\in I:\ g_q>j} P_q .
~~~

This uses pairwise coprimality over $\mathbb Q$ and monicity for integer division. The constraints need not be independent.

Write $D_z=\sum_{v\in\mathbb Z}e^{-v^2/(2z^2)}$. The conditional probability of this coset is at most

~~~math
                    (D_{\sigma e^{-l_j}}/D_\sigma)^{m_j}.
~~~

Indeed if the degree of the product is $d$, the first $`(m_j-d)_+`$ shifts give an integer basis for its multiples below that width. Every orthogonalized length is at least $`e^{l_j}`$ by Jensen on the product times a monic polynomial. Summing the integer coordinates successively in those directions costs at most $`D_{\sigma e^{-l_j}}`$ per coordinate, since translated Gaussian sums are maximal at zero. The remaining orthogonal component contributes at most one. Replacing $`(m_j-d)_+`$ by $m_j$ weakens the bound. This also covers the empty product.

Choose $r=\lfloor1/(\lambda h)\rfloor$ when $\lambda h$ is sufficiently small. Then all $l_j\le1$, and uniformly for $0\le z\le1$,

~~~math
          \ln(D_\sigma/D_{\sigma e^{-z}})
                         \ge z(1-Ce^{-cr}).
~~~

Indeed Poisson summation gives $D_t=\sqrt{2\pi}t(1+2\sum_{j\ge1}e^{-2\pi^2t^2j^2})$. The derivative of $\ln D_t$ with respect to $\ln t$ differs from one by at most $C e^{-cr}$ throughout $[\sigma/e,\sigma]$. Integrate that derivative.

Within each block $m_j$ decreases weakly with $j$. Thus $\sum_j m_j l_j\ge(\sum_j m_j)kh/b$ by the inequality for similarly ordered sequences. Summing over blocks and dividing by the Hölder exponent $r$ gives the native negative log peak at least $nh(1-Ce^{-cr})$. For larger $\lambda h$ the exponential-error bound holds trivially by increasing $C$. To obtain the absolute lower bound independent of $\lambda$, simply take $r=k=b=1$ in (7). Then $g_q=1$ for every $q$, $l_0=h$, and $\ln(D_{1/2}/D_{e^{-h}/2})\gg h$ for small $h$ by positivity of its derivative at zero. This completes (5).

## An arbitrary scalar combination

The unit in (4) can also be used in the [square deficit estimate (2)](derivative-upper-bounds-from-ordinary-sums-and-their-square.md#using-two-widths). To see this, the polynomial $Q$ at the later equal-codimension width in that proof divides the gcd of the rows of the minimizing lattice at width $n$, by the padding inclusion at the common threshold $\ln\sqrt2$. The latter gcd in the proof of (4) has exactly one nontorsion irreducible factor, of multiplicity one and marked at $x$. No cyclotomic factor of the gcd vanishes there. Since $Q(x)=0\bmod p$, it follows that $\ln M(Q)=H$. In particular, with $D=\deg Q$,

~~~math
   |S-nH|\ll \rho S,\qquad D\ll R/L,\qquad
   \ln T_Q(j)\le jH+O(\rho S)\qquad(1\le j\le 5n).                     \tag{8}
~~~

Here $T_Q(j)$ is the volume of the first $j$ coefficient shifts. The last inequality uses the nondecreasing excess $\ln T_Q(j)-jH$ and its increment bound beyond $n$.

Under either hypothesis on $m$ in (2), (4) forces $e_m=1$. For $m=2$ an index of two would give $\ln Y_2\le n(a+\epsilon(a))<3S/2$. For $m=3$ an index of at least two gives $\ln Y_3\le (3/2)n(a+\epsilon(a))<2S$.

Take $`I=\{1,\ldots,m\}`$. Each atom of $Z$ is a union of at most $\prod_{1\le q\lt m}Y_q$ atoms of $V_I$, since all the lower readings together with $Z$ determine the leading reading. Consequently

~~~math
 \begin{aligned}
   A(Z)&\ge A(V_I)-n\sum_{1\le q\lt m}a_q
       \\ &\ge n m H-O\big(n|a-H|+na e^{-c/a}\big)
         \ge mS-O\big(S(\rho+e^{-c/a})\big).
 \end{aligned}
~~~

We used (4), (5), $h\le6H$ and $\lambda\le9$. In fact the bound on the peak holds for an arbitrary function of all lower readings added to the leading one. Equivalently, even the optimal predictor for $F(x^m)$ given $(F(x^q))_{1\le q\lt m}$ has success probability at most $\exp(-mS+O(S(\rho+e^{-c/a})))$. To see this directly count the atoms of $V_I$ on the graph of the predictor.

There is a nontrivial bound on the peak even when $R/S$ is large. Put $w=\sum_{1\le q\lt m}q/e_q$. The same subtraction gives

~~~math
    A(Z)\ge n\big((m+w)H-wa\big)-O(S e^{-c/a})
          \ge S-O(S e^{-c/a}).
~~~

Indeed $H\ge 2a/3$, while $w\le1$ at $m=2$ and $w\le3$ at $m=3$.

For the simultaneous arcs use $r=\sqrt{R/n}\le\sqrt{2a}<1/4$. Orthogonality for two independent copies gives

~~~math
       e^{-A(Z)}\ge \frac1p\sum_{\xi\in\mathbb F_p}
                \prod_{i\lt n}\cos^2(\pi \xi f(x^i)/p)
                       \ge e^{-D_f(r)-Cnr^2}.
~~~

Since $nr^2=R\le \rho S$, this proves (2).

## Upper bounds for combinations with short coefficients

Suppose now the coefficients satisfy the hypothesis of (3). Write $v=\lfloor R/a\rfloor\le2n$, $N=mn+v$, and $K'=1+(m-1)\lceil K\rceil$. Each outcome is represented in the first $N$ ordinary powers of $x$ with integer digits of absolute value at most $K'$. Indeed at a given position and for any fixed $q$, each coefficient of the polynomial representing $c_q$ can contribute at most once. Translating the digit box gives digits $0,\ldots,2K'$. Each of the first $m$ blocks of width $n$ costs at most $S+O_K(R)$ in log support by the [sumset bound (4)](derivative-upper-bounds-from-ordinary-sums-and-their-square.md#smoothing-by-adding-copies-of-the-ordinary-support). For the remaining $v$ positions, binary log support is at most $av+5R\le6R$ by the prefix estimate, splitting at $n$ if necessary. Taking $2K'$ copies of this support costs $O_K(R)$.

It suffices for the arc constraints that the first $N$ powers of $x$ all have phases of absolute value at most $r/K'$, since the coefficient one-norm of each individual $f(x^i)$ is at most $K'$. Use the [simultaneous arc argument with a specified lattice](subset-sums-of-the-occupied-positions-in-a-multiple-or-a-binary-relation.md#the-size-of-a-simultaneous-short-arc) with the $N-D$ shifts of $Q$. For clarity its bound is

~~~math
                  D_f(r)\le\ln T_Q(N-D)+D\ln(CK'/r)+\ln4 .
~~~

Indeed the compactly supported Fourier kernel there gives independent centered integer digits of variance $O((K'/r)^2)$. Half their mass after orthogonal projection off the shifts lies in a ball of radius $O(\sqrt D K'/r)$. By the projected lattice count there this ball contains at most $T_Q(N-D)(CK'/r)^D$ points. The shift lattice is saturated by monicity, so each point determines the modular sum. Cauchy–Schwarz bounds the collision probability from below, and Fourier support bounds it from above by the arc proportion.

Finally $NH\le mS+O(\rho S)$ by (8), since $vH\ll R$. Also

~~~math
      D\ln(CK'/r)\ll_K (R/L)(1+L+W)\ll_K\rho S
~~~

by $\ln(n/R)=L+W-\ln2$. This proves (3).

These bounds allow slow ordinary growth at $x$. They require any such sequence in the stated range to retain large relative growth even after arbitrary cancellations against the smaller powers. They do not exclude the sequence.
