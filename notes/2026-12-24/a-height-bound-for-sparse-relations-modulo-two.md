# A height bound for sparse relations modulo two

## A bound uniform in the modulus

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$, log Mahler measure $H$ and absolute logarithmic height $h=H/d$. Suppose an integral Laurent polynomial $F$ has $k$ nonzero terms modulo $q\ge2$, of exponent span $M$, and

~~~math
                 F(\alpha)\in q\mathbb Z[\alpha].
~~~

Assume $F$ is nonzero modulo $q$. Discard terms zero modulo $q$. Divide the coefficients and modulus by their common gcd, and write $Q\ge2$ for the resulting modulus. The number of nonzero terms and their span are unchanged. A single term is impossible since $\alpha$ is a unit. For an absolute $c>0$,

~~~math
 \boxed{\displaystyle
     M h\ge\frac{c}{k^3}\min\left(1,\frac{\ln Q}{k\ln(2k)}\right).}  \tag{1}
~~~

In particular **every nonzero multiple of $P$ modulo two** of span at most $Ad$ has

~~~math
                       k^4\ln(2k)\gg 1/(AH).                          \tag{2}
~~~

Indeed reduction in $\mathbb Z[\alpha]$ modulo two is reduction by $P$ over $`\mathbb F_2`$, by monicity. This is a statement in the full quotient, with no separability requirement. Reduction at just one prime ideal over two would not give the same hypothesis.

Translate the exponents so they are $`0=s_1<s_2<\cdots<s_k=M`$, and denote the polynomial with divided coefficients by $f$. The key is to study sums of these exponents in a **short sliding interval**. Its length determines the archimedean cost, even if the whole sumset is much longer.

## Ordinary support on a set of sums

For integers $l\ge0$ let $`B_l`$ consist of sums of $l$ members of $`\{s_1,\ldots,s_k\}`$, allowing repetitions. Set $`B_0=\{0\}`$. For $l\ge k$ and every nonempty $`U\subseteq B_l`$,

~~~math
   S(U)=\ln\left|\sum_{i\in U}\{0,\alpha^i\}\right|
               \gg |U|\left(\frac{\ln(2k)}{k\ln(2l)}\right)^3 .      \tag{3}
~~~

To prove this take one representation $`i=s\cdot x_i`$ with nonnegative integer coordinates summing to $l$ for each $i$. Use **all** nonzero binary difference equations

~~~math
          \sum_{i\in U} c_i Z^{x_i}=0,\qquad c_i\in\{0,1,-1\},
                   \qquad \sum_{i\in U} c_i\alpha^i=0 .
~~~

If there are none then $`S(U)=|U|\ln2`$. Otherwise apply the [simultaneous hypersurface model](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) with parameter $t=l$ and $C=2$. Indeed the log coefficient one-norm is at most $k\ln(l+1)\le l^2$, and each equation uses distinct exponents after evaluation. This input allows arbitrarily many equations. There is one irreducible Laurent equation $R$ in a free character group through the marked point, dividing every restricted equation. The restricted characters of the $`x_i`$ are distinct by their original exponents.

We retain the numerator logarithm in the measure estimate. The [separating direction in that proof](a-polynomial-bound-on-the-last-lattice-minimum.md#separating-the-characters) gives a positive one-variable span $`D_R`$ of $R$ with $`\ln(3D_R)\ll k\ln(2l)`$, using its polynomial bound for the last lattice minimum. Hence the [one-variable estimate (1)](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives

~~~math
            m(R)\gg\left(\frac{\ln(2k)}{k\ln(2l)}\right)^3 .
~~~

Here $m$ is log Mahler measure over all variables, and the model excludes its cyclotomic alternative. For this comparison use monotonicity of $\ln v/v$ for $v\ge e$ and a constant lower bound for $\ln3\le v\le e$.

In the fraction field of the Laurent ring over $\mathbb Q$ modulo $R$, every lattice of relations on the restricted characters has log covolume at least its rank times $m(R)$ by the [coefficient isometry and Jensen bound (4)](a-hypersurface-of-controlled-measure-for-any-list-of-powers.md#a-model-that-preserves-the-relations). The [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) then gives log support at least $`|U|\min(m(R),\ln\sqrt2)/48`$ there. Every original binary equality survives in the model, so this is a lower bound for $S(U)$. This proves (3).

## Many congruences in a short interval

For $1\le r\le l$,

~~~math
           1-\frac{|B_{l-r}|}{|B_l|}\le \frac{kr}{l}.               \tag{4}
~~~

Indeed among weak compositions of each length into $k$ parts, mark the lexicographically first representation of each sum. These marked vectors are closed under coordinatewise decrease, since a better representation of a smaller vector could be translated back. The uniform compositions at successive lengths can be coupled by increasing part $i$ from a vector $x$ of length $v$ with probability $`(x_i+1)/(v+k)`$. The next vector is uniform since its incoming numerators sum to $v+1$. Thus the marked fraction is nonincreasing, giving

~~~math
 \frac{|B_{l-r}|}{|B_l|}
  \ge \frac{\binom{l-r+k-1}{k-1}}{\binom{l+k-1}{k-1}}
  =\prod_{j=1}^{k-1}\left(1-\frac{r}{l+j}\right).
~~~

Set $W=\lceil lM/k\rceil$ and assume $`kr<l`$. For an integer $b$ put

~~~math
       U=B_l\cap[b,b+W),\qquad V=B_{l-r}\cap[b,b+W-rM).
~~~

There exists a choice with $U\ne\varnothing$ and

~~~math
                1-|V|/|U|\le 2kr/l .                               \tag{5}
~~~

In fact the sums of their sizes over $b$ are $`W|B_l|`$ and $`(W-rM)|B_{l-r}|`$, and $V\subseteq U$ since $`s_1=0`$. Apply (4).

Every $T^v f^r$ for $v\in V$ is supported in $U$ and vanishes at $\alpha$ modulo $Q^r$. Its translates give an injective coefficient map from $(\mathbb Z/Q^r)^{V}$ to $(\mathbb Z/Q^r)^{U}$. For each prime dividing $Q$, the polynomial $f$ is nonzero modulo this prime by the common gcd reduction. Thus multiplication by $f^r$ is injective over that residue field. Successive division of a putative kernel vector by the prime gives injectivity over the prime power, and then over the whole modulus. Consequently there are at most $`Q^{r(|U|-|V|)}`$ readings on $U$ modulo $Q^r$.

If

~~~math
                   k\ln(l+1)+(lM/k)h< r\ln Q,                       \tag{6}
~~~

then binary readings agree modulo $Q^r$ only when they agree exactly. Indeed a nonzero binary difference shifted to begin at exponent zero has at most $(l+1)^k$ terms and degree less than $lM/k$, since its integer span is at most $W-1$. The geometric mean of its absolute values at all conjugates is at most the exponential of the left side of (6). Divisibility by $Q^r$ would give a lower bound $Q^r$ by the integer norm. Hence (5) gives

~~~math
                   S(U)/|U|\le 2kr^2\ln Q/l .                        \tag{7}
~~~

## Parameter choice

First suppose $\ln Q\le4k\ln(2k)$. For a sufficiently large absolute constant $A$ choose

~~~math
   r=\left\lceil\frac{A k\ln(2k)}{\ln Q}\right\rceil,
   \qquad l=\left\lceil A k^4 r^2\ln Q\right\rceil .
~~~

Then $`kr<l`$, $\ln(2l)\ll\ln A+\ln(2k)$ and $k\ln(l+1)\le r\ln Q/2$. The right side of (7) is at most $2/(Ak^3)$, whereas (3) is at least an absolute constant times $1/(k^3(1+\ln A)^3)$ per site. Choose $A$ once so these contradict each other. Therefore (6) fails and

~~~math
             Mh\ge\frac{kr\ln Q}{2l}
                    \gg\frac1{k^3 r}
                    \gg\frac{\ln Q}{k^4\ln(2k)} .
~~~

## Large moduli

Suppose $\ln Q>4k\ln(2k)$. Partition the $k$-dimensional residue cube into $J^k$ boxes by equal real intervals in each coordinate, where $J=\lfloor Q^{1/(2k)}\rfloor$. The $Q$ scalar multiples of the coefficient tuple modulo $Q$ are distinct, and $`J^k<Q`$. A difference within a box gives a nonzero polynomial on the same exponents with coefficients of modulus at most $Q/J$ and value divisible by $Q$ at $\alpha$. If $`Mh<1`$ then its value is zero by the norm bound $`k(Q/J)e^{Mh}<Q`$.

For completeness an exact relation on these exponents forces $Mh\gg k^{-3}$ even with unrestricted coefficients. For any nontorsion unit $\beta$ of degree $D$ and height $`h_0\le1`$, let $`z_i`$ be its conjugates folded into the closed unit disk, preserving angles and replacing radii above one by their reciprocals. We have

~~~math
       \left|D^{-1}\sum_i z_i/|z_i|\right|\ll h_0^{1/3}.             \tag{8}
~~~

Indeed for conjugates $`\beta_i,\beta_j`$ their distance divided by $`\max(1,|\beta_i|)\max(1,|\beta_j|)`$ is at most $`|1-z_i\overline{z_j}|`$. Use the nonzero integral discriminant, and take $u=e^{-1/D}$. Since $`|1-uv|^2\ge u|1-v|^2`$ for $`|v|\le1`$, summing logarithms gives

~~~math
       \sum_{i,j}\ln|1-u z_i\overline{z_j}|
                       \ge -2D^2 h_0-O(D\ln(2D)).
~~~

The diagonal terms use $1-u\gg1/D$. Expanding the logarithm, the negative of the left side is at least $`u|\sum_i z_i|^2`$. Now $`\ln(2D)/D\ll h_0^{2/3}`$ by the [degree lower bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length), and the mean radial change to the circle is at most $`2h_0`$. This proves (8).

Put $`\epsilon=Mh<1`$ and normalize an exact relation to Euclidean coefficient norm one. The Gram matrix of the $k$ angular columns of $`\alpha^{s_i}`$ under uniform embeddings has diagonal one and off-diagonal magnitudes $O(\epsilon^{1/3})$, by (8) at each quotient. Each embedding of the field generated by the quotient occurs equally often. Thus the mean squared modulus of the angular combination is at least $1-O(k\epsilon^{1/3})$. On the other hand, divide the exact relation at each embedding by the largest modulus of its powers $`\alpha^{s_i}`$. Each resulting power differs from its angular value by a distance whose square is at most $`M|\ln|\sigma\alpha||`$, using $(1-e^{-v})^2\le v$ for $v\ge0$. The mean squared modulus of the angular combination is therefore at most $2k\epsilon$ by Cauchy–Schwarz. This forces $\epsilon\gg k^{-3}$ and completes (1).
