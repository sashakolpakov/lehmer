# What one short orbit recovers from the ordinary bits

Take an odd prime $p$, set $n=\lceil\log_2 p\rceil$ and fix $x\in\mathbb F_p^\times$. Suppose $L\ge2n$ and at least one $\xi\ne0$ has
~~~math
    \sum_{j=0}^{L-1} y_j(\xi)^2\le\delta^2,\qquad
      y_j(\xi)=[\xi x^j]_p/p,\qquad 0<\delta\le1/2 ,
~~~
with centered representatives. Select any nonempty collection of such orbits, possibly just one. Let $F$ be their [common shortest recurrence](a-rank-penalty-for-one-orbit-without-boundary-losses.md), a monic integer polynomial of degree $1\le t<n$ with $|F(0)|=1$ and $F(x)=0\bmod p$. Write $H=\ln M(F)$, so $H<(\ln p)/L$.

The same prime and multiplier will be used throughout. No exceptional primes are removed.

## The transfer on any set of positions

Let $I$ be a nonempty subset of $[0,m)$ with $m+t-1\le L$. With independent fair bits form the polynomial $U=\sum_{j\in I}B_jT^j$ and put
~~~math
   X=U(x)\bmod p,\qquad Z=U\bmod F,\qquad
   r=\dim_{\mathbb Q}\mathrm{span}\{T^j\bmod F:j\in I\}.
~~~
The second reading is the full integer remainder under monic division. Write $\mathcal H$ for Shannon entropy in nats. Define
~~~math
          b=\left\lfloor\frac{L}{m+t-1}\right\rfloor,\qquad
          u=\frac{b}{2\delta^2},\qquad
          \eta=\min\{0.64,\ 3(1+u)e^{-u}\}.
~~~

**Theorem.** The following bounds hold simultaneously for every such $I$.
~~~math
 \begin{aligned}
      0\le\mathcal H(Z)-\mathcal H(X)&\le r\eta,
      \\ \mathcal H(X)&\ge(\ln2-\eta)r .
 \end{aligned}                                                         \tag{1}
~~~
There is a family of at least $2^{|I|}\exp(-r\eta)$ words on which the partitions by $X$ and $Z$ agree exactly. One can also guarantee a family of size at least $2^{|I|}(1-2re^{-u})$. Every pair of words, without restriction to a family, agrees at $X$ exactly when it agrees at $Z$ if its Hamming distance is less than $b/\delta^2$.

For example at $m=n$, $L=Kn$ with integer $K\ge2$, the entropy loss is $O(r K e^{-K})$ even at radius $1/2$. The family of exact agreement has relative size tending to one whenever $r e^{-K}\to0$. The full cost for all positions through $m=L-t+1$ is at most $0.64r<r\ln2$, which preserves a positive fraction of the rank even at the end of the orbit.

**Simultaneous modular readings.** Every additional quotient reading annihilating $F$ factors through $Z$. Consequently the total extra entropy of *all* these readings given $X$ is at most $r\eta$. On the same family of exact agreement, none can split a class of $X$. Examples include the following.

* If $\overline F$ modulo $p$ has multiplicity $l$ at $x$, this applies to all the first $l$ Hasse derivatives at $x$, including the zeroth. It holds jointly at all roots of $\overline F$ with their full multiplicities.
* Any reading modulo $p^a$ at an integer $z$ satisfying $F(z)=0\bmod p^a$ can be included. More generally it applies modulo $(p^a,(T-z)^j)$ whenever the first $j$ Hasse derivatives of $F$ at $z$ vanish modulo $p^a$.

This statement covers precisely the indicated divisibility condition. The argument does not assume that a simple root has a repeated lift.

## The independent readings

For each selected orbit choose the lightest among $b$ disjoint consecutive blocks of length $m+t-1$, starting the blocks at index zero. Its squared norm is at most $\delta^2/b$. From the block take the $t$ consecutive windows of length $m$.

An integer polynomial $D$ of degree below $m$ pairs to zero with these windows for the orbit $\xi$ exactly when $F_\xi\mid D$, where $F_\xi$ is that orbit's shortest recurrence. To see this, extend the word in both directions by its invertible recurrence. It is annihilated by $F_\xi$ as a bi-infinite sequence under the shift. If $D$ pairs to zero on these windows, then applying $D$ to the sequence gives a sequence satisfying $F_\xi$ with $t\ge\deg F_\xi$ consecutive zeros. It vanishes everywhere. Dividing $D$ by $F_\xi$ would then give a shorter annihilator if the remainder were nonzero. Conversely every multiple annihilates the entire sequence. The same argument works over the rationals.

For all selected blocks together the kernel therefore consists of the multiples of $F$, their least common multiple. Restrict to the positions in $I$ and take $r$ independent rows $w_i$ of the resulting rational matrix. The real vector
~~~math
                  V_i=\sum_{j\in I}(B_j-1/2)w_{ij},\qquad 1\le i\le r
~~~
has exactly the same partition as $Z$. Modulo one each coordinate is a known translate of the image of $X$ under multiplication by some nonzero residue and division by $p$. This remains true for rows from different starting points. In particular $X$ determines every $V_i\bmod1$.

Put $C_i=\lfloor V_i+1/2\rfloor$. Given $X$ and these integers, each $V_i$ is known exactly. Thus
~~~math
      \mathcal H(Z)-\mathcal H(X)
       =\mathcal H(Z\mid X)\le\mathcal H(C)\le\sum_i\mathcal H(C_i).
~~~
For the sparse-pair assertion, agreement at $X$ makes every row pairing with the difference integral. At Hamming distance $h<b/\delta^2$, Cauchy–Schwarz gives absolute value at most $`\sqrt h\,\delta/\sqrt b<1`$. This forces all pairings to vanish.

## Bounding the entropy of the integers

Each row has squared norm at most $\delta^2/b$. Since $\cosh v\le e^{v^2/2}$, the moment generating function of $V_i$ at $s$ is at most $\exp(s^2\delta^2/(8b))$. Taking the two exponential tails gives
~~~math
         \Pr(|C_i|\ge j)\le 2\exp(-u(2j-1)^2),\qquad j\ge1 .
~~~
For an integer random variable $C_i$ and $\lambda>0$, comparison with the distribution proportional to $e^{-\lambda|k|}$ gives
~~~math
      \mathcal H(C_i)\le
           \ln\frac{1+e^{-\lambda}}{1-e^{-\lambda}}
                         +\lambda\,\mathbb E|C_i|.
~~~
With $\lambda=u\ge2$ the first term is at most $3e^{-u}$ and the mean is at most $\sum_{j\ge1} 2e^{-uj}\le3e^{-u}$.

For a uniform bound through the last window, the fourth moment of a centered sum of fair bits is at most three times its variance squared by expansion. Since $\mathbb E V_i^2\le1/16$, the first tail is at most $16\mathbb E V_i^4\le3/16$. The sum of the remaining tails is below $10^{-6}$ by the exponential bound with $u=2$. Use $\lambda=\ln10$ to get
~~~math
            \mathcal H(C_i)\le\ln(11/9)+(3/16+10^{-6})\ln10<0.64 .
~~~
This proves the first line of (1). The native entropy is at least $r\ln2$, by fixing all bits outside a set of $r$ independent columns. The second line follows. The largest atom of $C$ has probability at least $\exp(-\mathcal H(C))$. Alternatively use the zero vector and the union bound. Inside either family $X$ determines $Z$, completing the proof.

## A degree and measure bound for ordinary sums

Define
~~~math
      I(v)=\frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2,
                 \qquad z=\sqrt{1-e^{-2v}}\quad(v\ge0).
~~~
Let $h_m(x)$ be the Shannon entropy at the first $m$ consecutive powers. For every $t\le m\le L-t+1$ we have
~~~math
 \begin{aligned}
        h_m(x)&\ge t(\ln2-\eta)+\sum_{j=t}^{m-1}
           I\!\left(H+\frac{t}{2j}\ln(1+e^{-4jH/t})\right)
        \\ &\ge t(\ln2-\eta)+(m-t)I(H)
            + c t\ln\!\left(\min\{m/t,1/H\}\right) .
 \end{aligned} \tag{2}
~~~
Here $c>0$ is absolute and $1/H$ means infinity when $H=0$. In particular at $m=n$, as $K=\lfloor L/n\rfloor\to\infty$, the lower bound is at least
~~~math
              (1-O(1/K))nH+c' t\ln(2\min\{n/t,K\})
~~~
with an absolute $c'>0$. The log support is at least the Shannon entropy. The degree term involves the joint recurrence of all the selected orbits.

We give the details because $F$ can have several factors. Let $v_j$ be the column of $T^j\bmod F$ in the power basis and $G_j=\sum_{i<j} v_i v_i^{\mathsf T}$. For $j\ge t$, $\sqrt{\det G_j}$ is the volume of the first $j-t$ shifts of $F$ by complementary minors. Set $D_j=\frac12\ln(\det G_{j+1}/\det G_j)$. The $D_j$ decrease weakly by shifting an optimal real monic multiple of $F$. If $A$ is the companion matrix of multiplication by $T$, then $G_{2j}=G_j+A^jG_j(A^j)^{\mathsf T}$. With $B=G_j^{-1/2}A^jG_j^{1/2}$,
~~~math
    e^{2jD_j}\ge\det(I+BB^*)\ge\prod_{\alpha}(1+|\alpha|^{2j})
~~~
where $\alpha$ runs over roots with multiplicity. Indeed triangularize $B$ unitarily and retain the diagonal-index minors in Cauchy–Binet for $[I,B]$. Factoring out the larger terms and using convexity of $\ln(1+e^{-2jv})$ in $v$ with $\sum_\alpha |\ln|\alpha||=2H$ gives
~~~math
                   D_j\ge H+\frac t{2j}\ln(1+e^{-4jH/t}).
~~~

The contribution of the next bit to the native entropy is at least $I(D_j)$. For clarity replace all bits by independent fair signs, which preserves the entropy. For their sum $S$ through position $j$, put $W=v_j^{\mathsf T}G_{j+1}^{-1}S$. Then $\mathbb E W^2=\mathbb E[W\epsilon_j]=v_j^{\mathsf T}G_{j+1}^{-1}v_j=1-e^{-2D_j}$ by the determinant lemma. Consequently the posterior mean $\mathbb E[\epsilon_j\mid S]$ has second moment at least this large by Cauchy–Schwarz. The information of the last sign in $S$ is the expectation of the function defining $I$ at that posterior mean in place of $z$. It is increasing and convex as a function of the square of the mean by its power series. This proves the increment bound by Jensen. Conditioning on that last sign leaves a translate of the preceding sum. This is the [finite leverage argument](which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#accumulating-the-gain-in-the-ordinary-binary-word), here used over the full quotient by $F$.

The first $t$ signs have entropy $t\ln2$. Sum the increments and apply (1). For $j\le t/H$ the correction inside $I$ is at least $(t/(2j))\ln(1+e^{-4})$. Throughout the comparison $H<(\ln2)/2$ and the arguments are at most $\ln2$, so $I'(v)=e^{-2v}\mathrm{arctanh}(z)/z\ge1/4$ with its continuous value at zero. Summing $1/j$ proves (2). Finally $H\le(\ln2)/K$, $I(H)=H+O(H^2)$ and $\eta=O(K e^{-K})$ at $m=n$, giving the stated asymptotic bound.

## Many strides at the same prime

Suppose now that $\mathrm{ord}_p(x)>2n^2$. Let $P$ be any irreducible factor of $F$ vanishing at $x\bmod p$, let $\alpha$ be one of its roots, and set $d=\deg P$, $H_P=\ln M(P)$. This is a nontorsion unit by the order condition. For every integer $1\le s\le K-1$ write $d_s=[\mathbb Q(\alpha^s):\mathbb Q]$. Then
~~~math
         h_n(x^s)\gg d_s+n\frac{s d_s}{d}H_P .                         \tag{3}
~~~
The constants are absolute, with all strides treated simultaneously. To prove this take the mask $0,s,\ldots,(n-1)s$. Its width plus $t-1$ is at most $L$. For any such mask (1) gives
~~~math
        \mathcal H(X)\ge(1-0.64/\ln2)\mathcal H(Z)
~~~
since $\mathcal H(Z)\ge r\ln2$. The $F$-value determines the value at $\alpha$. On this mask the latter is an ordinary sum at $\alpha^s$. Its log measure is $s d_s H_P/d$ by counting all embeddings. This is at most $sH\le\ln2$. The native entropy argument above for the minimal polynomial of $\alpha^s$ gives the first $d_s$ bits in full and at least $I(s d_s H_P/d)$ per remaining bit. Since $I(v)\ge v/4$ on $[0,\ln2]$, this proves (3).

One can retain the entire stride factor without any degree loss. For a positive integer $s$ write $e_s=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]$ and call $s/e_s$ its effective stride. Every positive integer $a$ occurs as an effective stride. To see this, use the [power-field iteration](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor). Start with $s_0=a$ and set $s_{j+1}=a e_{s_j}$. Each term divides the next by induction, because $r\mid s$ implies $e_r\mid e_s$ by the tower law. The terms are bounded by $ad$, so the sequence stabilizes at $s=a e_s$.

For any such $a\le K-1$ take the corresponding $s$, set $e=e_s$, so $s=ea$, and use
~~~math
       I_{e,a}=\{i+eaj: 0\le i\lt e,\quad 0\le j<\lfloor n/e\rfloor\}.
~~~
These are $q=e\lfloor n/e\rfloor$ positions, all below $an$, with $d\le q\le n$ and $q\ge n/2$. Then
~~~math
 \begin{aligned}
      \mathcal H\left(\sum_{k\in I_{e,a}} B_k x^k\right)
               &\ge d\ln2+(q-d)I(aH_P)-0.64t,
      \\ \mathcal H\left(\sum_{k\in I_{e,a}} B_k x^k\right)
               &\gg d+n a H_P .
 \end{aligned}                                                         \tag{4}
~~~
Indeed $\alpha^s$ has degree $d/e$ and log measure $aH_P$. The powers $1,\alpha,\ldots,\alpha^{e-1}$ are independent over $\mathbb Q(\alpha^s)$, so the native reading at $\alpha$ separates $e$ independent ordinary readings at $\alpha^s$ of length $\lfloor n/e\rfloor\ge d/e$. Applying the native entropy argument to each gives a total at least $d\ln2+(q-d)I(aH_P)$. The additive and multiplicative forms of (1) prove the two lines respectively, since $aH_P\le\ln2$ and $I(aH_P)\ge aH_P/4$.

In particular, if $KH_P$ is bounded below by a fixed positive constant, effective strides comparable with $K$ give exponential growth in $n$ from this mask at the original prime. For $e=1$ this is the ordinary reading at $x^s$. The conclusion still allows slow growth on the first $n$ consecutive positions at $x$ itself.

## Many surviving frequencies at a shorter width

The independent readings also yield actual small frequencies at this same prime. For $0<\rho\le1/2$ let
~~~math
          N_I(\rho)=\#\left\{\omega\in\mathbb F_p:
                     \sum_{j\in I}[\omega x^j]_p^2\le p^2\rho^2\right\}.
~~~
Include zero. For the earlier $r,b$,
~~~math
           N_I(\rho)\ge\frac12
             \#\{a\in\mathbb Z^r:\|a\|_2^2\le b\rho^2/(2\delta^2)\}.    \tag{5}
~~~
Draw $a$ uniformly in this integer ball. The symmetry of each sign separately gives
~~~math
         \mathbb E\left\|\sum_i a_i w_i\right\|_2^2
              =\sum_i \mathbb E a_i^2\,\|w_i\|_2^2
              \le(\delta^2/b)\mathbb E\|a\|_2^2\le\rho^2/2 .
~~~
At least half of the vectors therefore have image of norm at most $\rho$. Such an image already consists of centered representatives divided by $p$, since $p$ is odd. Modulo one it is a frequency on the given mask by linearity. Distinct coefficient vectors have distinct real images by independence, and among these centered images the frequency determines the whole image. This proves (5).

At the original word with all $n$ positions the rank is $t$. For $K\ge8$ and $\rho=1/2$ we get
~~~math
          \ln N_{[0,n)}(1/2)\gg
               \min\{K,t\}\ln\left(1+\frac{\max\{K,t\}}{\min\{K,t\}}\right).
~~~
Indeed the squared radius on the right in (5) is at least $K/4$. If $K\ge4t$, count all vectors with each coefficient of magnitude at most $\lfloor\sqrt{K/(4t)}\rfloor$. Otherwise use the $2^j\binom tj$ vectors with $j=\lfloor K/4\rfloor$ nonzero entries, each of modulus one. The inequality $\binom tj\ge(t/j)^j$ gives the stated order in this case as well.

This bound uses only one long surviving orbit and its rank if the initial collection has one element. The [pointwise spectral formula](a-pointwise-spectral-count-from-one-shift-determinant-at-the-original-multiplier.md) estimates the log deficit from $p$ using a determinant minimization. The direct count (5) also applies when a small positive log count could be lost in the error of a log deficit estimate.

## The entire growth profile at the last surviving orbit

Here is a consequence at the longest orbits. In each prime interval $2^{n-1}<p\le2^n$ let $T_n$ be the maximum length of an orbit of squared norm below $1/4$ with multiplier of order above $2n^2$, as in the [escape time comparison (9)](one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Take the maximum as zero if necessary. Write $H_j$ for the least log Mahler measure of a nontorsion unit of degree at most $j$.

Suppose the uniform exponential growth assertion fails. For $n=2^j$, outside a set of indices $j$ with finite sum of reciprocals, the following conclusions then hold at **every** maximizing pair $(p,x)$ with $L=T_n$.

1. The common recurrence for all the surviving words has exactly one noncyclotomic irreducible factor, of multiplicity one. Write $H_P$ for its log measure. We have $LH_P/\ln p\to1$.
2. Uniformly throughout $0\le m\le L$, writing $Y_m(x)$ for the ordinary support size,
~~~math
       \boxed{\displaystyle
           h_m(x)=\frac mL\ln p+o(n),\qquad
           \ln Y_m(x)=\frac mL\ln p+o(n).}                             \tag{6}
~~~
3. Some mask in (4) gives entropy at least $nI(\ln2)-o(n)$ at this same multiplier with at most $n$ bits. For every positive integer $a=o(K)$ the profile (6) also holds on just one block of $e$ positions out of every $ea$, with $e$ chosen as in (4).

In particular even under failure of the conjecture, the entropy at the end of such an orbit is $(1-o(1))\ln p$. This estimate allows nonuniformity at smaller scales.

### Regular degrees

The [binary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) gives $H_n\to0$ under the hypothesis. Put $d_n=\lfloor n/(\ln n)^4\rfloor$. The escape time comparison gives
~~~math
      (1-O((\ln n)^{-3}))\,\frac{n\ln2}{H_{d_n}}
                     \le T_n<\frac{n\ln2}{H_n}.
~~~
For clarity, $H_{d_n}/H_n\to1$ on the stated scales. Indeed $g_j=\ln(1/H_{2^j})$ is nondecreasing and $O(\ln(2j))$ by the degree estimate in that comparison. On $J\le j<2J$ put $a=\lceil C\ln J\rceil$ for a suitable absolute constant. The sum of $\ln(H_{d_n}/H_n)$ over the block is at most the sum of $g_j-g_{j-a}$ there, which is $O((\ln J)^2)$ by telescoping. Discard the indices where the summand exceeds $(\ln J)^4/J$. The sum of their reciprocals over each block is $O((\ln J)^{-2})$, summable over $J=2^i$.

Consequently $L H_n/\ln p\to1$ and $K=\lfloor L/n\rfloor\to\infty$. Since $F(x)=0\bmod p$ and the order is above $2n^2$, the marked factor is noncyclotomic. All noncyclotomic factors are unit polynomials of degree below $n$, so each one costs at least $H_n$ in log measure. The bound $LH<\ln p$ therefore allows exactly one, counted with multiplicity. This proves the first conclusion. Also the [common rank penalty (2)](a-rank-penalty-for-one-orbit-without-boundary-losses.md) gives
~~~math
             \frac t2\ln(K-1)\le \ln p-(L+1)H=o(n).
~~~
In particular $t=o(n)$ and $t\ln(\mathrm e L/t)=o(n)$, using $t\ln(n/t)=o(n)$ as well.

### Matching upper and lower bounds

For $t\le m\le L-t+1$, (2) gives
~~~math
           h_m(x)\ge (m-t)I(H)\ge mH-O(t+LH^2)
                          =\frac mL\ln p-o(n)
~~~
uniformly. For an upper bound let $V_j(F)$ denote the volume of the first $j$ shifts of $F$. Since each shift contributes a factor at least $e^H$, [equation (3) for the orbit](a-rank-penalty-for-one-orbit-without-boundary-losses.md#no-loss-of-either-endpoint) implies
~~~math
         V_{m-t}(F)\le p\delta^t
                            \exp(-(L-t+1-m)H),\qquad \delta=1/2 .
~~~
The number of native remainders in width $m$ is at most
~~~math
                         2^t\binom mt^{1/2}V_{m-t}(F).
~~~
Indeed the $t$ by $m$ integer matrix with columns $v_j$ starts with the identity. Attach the unit half-open cube to every distinct integer value of the binary sum of its columns. They are disjoint and fit in the image of $[0,2]^m$. Its volume is $2^t$ times the sum of absolute maximal minors by the zonotope formula. Cauchy–Schwarz and $\det G_m=V_{m-t}(F)^2$ give the bound. See also the [volume argument on a partial period](complete-periods-and-the-prime-coset-constraint.md#why-a-partial-period-cannot-produce-a-small-cyclotomic-witness).

Since the native remainder determines $X$, the log support at $x$ is at most
~~~math
        \ln p-(L-t+1-m)H+\frac t2\ln(\mathrm e L/t)
                          =\frac mL\ln p+o(n).
~~~
Both entropy and log support are nondecreasing on prefixes, and are between zero and $\ln p$. This extends the estimates to the two omitted intervals of length at most $t$ and proves (6).

### The profile on a fraction of the positions

Given an integer $1\le a\le K-1$ and the corresponding $e$ as above, use in each prefix the positions congruent to $0,\ldots,e-1$ modulo $ea$. For $m\le L-t+1$ there are $q_m=e\lfloor m/(ea)\rfloor=m/a+O(e)$ positions in the complete blocks. If $q_m\ge d$, the first bound of (4) with $q_m$ replacing $q$ applies verbatim to the complete blocks. Adding the remaining independent bits cannot lower entropy. If $q_m<d$ then $m/a<d+e\le2t$. Thus in either case the entropy on the chosen positions is at least
~~~math
                     \frac ma I(aH)-O(t).
~~~
The log support is bounded above by $\ln Y_m(x)$, since the unused bits may be set to zero. For $a=o(K)$, the lower bound is $mH-O(LaH^2+t)=mH-o(n)$, which proves (6) for these masks as well, extending to $m=L$ by monotonicity.

Finally take $a=K-1$. Now $aH\to\ln2$ and $q=n-O(t)$ in (4), giving the asserted $n I(\ln2)-o(n)$ bound.

A uniform lower bound proportional to $n$ at the original consecutive width $m=n$ remains open, since $n/L\to0$ in this argument.
