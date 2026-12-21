# All integer alphabets from the half-bit deficit

## From a random list to every choice of positions

Take an odd prime $p$, $x\ne0$ modulo $p$, an even width $n$ and $k\ge1$. As in the [half-bit bound](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#one-number-at-each-sample-size), take a list $D$ of $k$ independent uniform draws from $0,\ldots,n-1$. Given the list use independent fair bits. Let $H_y(D)$ be the collision entropy in bits of the sum with powers of $y$. Put

~~~math
      \Delta=\tfrac12-\frac1k\mathbb E(H_{x^2}(D)-H_x(D)),
       \qquad q=k/n,\qquad E=\Delta k .
~~~

Take $k$ sufficiently large and $\Delta$ smaller than an absolute positive constant. Use base two for entropy. All constants are absolute. Let $I$ be **any** set of positions in an interval of width $w\le 2n$. For each $i\in I$ choose a finite nonempty set of integers $A_i$. Define

~~~math
             V=\left\{\sum_{i\in I}a_i x^i\bmod p:
                                      a_i\in A_i\right\},\qquad
             L=\sum_{i\in I}(\max A_i-\min A_i).
~~~

Then

~~~math
       \boxed{\displaystyle
             \log_2|V|\le\frac{kw}{2n}
                         +O\left(E\ln(2+L/E)\right).}                 \tag{1}
~~~

The condition on the individual alphabets may be dropped if every vector used has $\sum |a_i|\le L$ and $|I|\le L$. In particular (1) holds for **all** integer sums of total absolute coefficient at most $L$ on the full interval when $L\ge w$.

For binary sums on the whole interval there is a matching lower bound for the leading term,

~~~math
     \frac{kw}{2n}-O(E)
            \le\log_2|V|\le \frac{kw}{2n}+O(E\ln(2+w/E)).              \tag{2}
~~~

The upper bound is simultaneous over all choices, including lists designed after seeing the multiplier. On at most $k$ sites among the first $n$ powers, binary support is at most $2^{k/2+O(\Delta k\ln(1/\Delta))}$. On the full $n$ sites the error in bits per draw is $O(\Delta\ln(2+1/(q\Delta)))$. It vanishes if $\Delta\ln(1/q)\to0$.

The proof encodes phase information by repeated noisy observations in the prime cycle. The cost of increasing the precision by a factor of two is $O(E)$ bits. A rank bound converts phase precision into a count of distinct sums.

## A frequency distribution with small addition cost

Write $`\|a\|`$ for distance to the nearest integer and put

~~~math
    s_i(u)=\sin^2(\pi u x^i/p),\quad S_J(u)=\sum_{i\in J}s_i(u),\quad
    z_0=q\ln2,\quad F_z(J)=-\log_2\mathbb E_u e^{-zS_J(u)}
~~~

where $u$ is uniform in the prime cycle. The [two slopes (1) and (2)](intervals-and-selected-powers-at-the-half-bit-bound.md#the-two-slopes) give, for every interval $J$ of length at most $2n$,

~~~math
               F_z(J)=\frac{k|J|}{2n}+O(E)
                         \qquad(z_0\le z\le 2z_0).
~~~

The lower bound in (2) follows immediately. The binary collision probability is the mean product of $1-s_i$ on the interval. This is at most $2^{-F_{z_0}(J)}$ since $z_0\le1$ for sufficiently small deficit by the [repeat loss](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#repeated-positions-and-the-half-bit-bound). Use Cauchy–Schwarz on the support.

For the upper bound first take $w\le n$. Pad each side of the interval by $b=\lceil C_0\Delta n\rceil$ positions to form $J$, with $C_0$ a sufficiently large fixed constant. We have $|J|\le 2n$ and $kb/n=O(E)$ by the repeat loss. Take $X$ with probability proportional to $\exp(-2z_0 S_J)$ on the cycle. Then

~~~math
       \mathbb E S_J(X)\ll\Delta n,\qquad
       \max_{i\in I}\mathbb E s_i(X)\le 10^{-9}.                       \tag{3}
~~~

The first bound follows by taking the secant from $z_0$ to $2z_0$ and using concavity in $z$. For each $i\in I$, restrict the tilt to any interval of length $b$ containing $i$ within $J$. By the [nonnegative correlations for the tilt](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates) this can only increase the expectation of $s_i$. Average over the $b$ placements. Translation permutes frequencies, so this upper bound is at most $O(\Delta n/b)$ by the first estimate on a length-$`b`$ interval. Choose $C_0$ accordingly.

In bits,

~~~math
   \mathsf H(X)=\log_2 p-F_{2z_0}(J)+2q\mathbb E S_J(X)
                 =\log_2 p-kw/(2n)+O(E).
~~~

Any integer combination $U$ of copies of $X$ with sum of absolute coefficients at most four satisfies

~~~math
                        \mathsf H(U)\le\mathsf H(X)+O(E).             \tag{4}
~~~

Indeed $\sqrt{S_J}$ is subadditive by the sine addition formula and the triangle inequality, so $\mathbb E S_J(U)\le16\mathbb E S_J(X)$, even without independence. Nonnegativity of the relative entropy of $U$ with respect to $X$ gives
$\mathsf H(U)\le\log_2 p-F_{2z_0}(J)+2q\mathbb E S_J(U)$.

## Recovering small phases at increasing precision

For an integer $r$ sufficiently large, we construct $O(r)$ integer multipliers in a fixed number of lists. Each list starts with $1$ or $2$ and moves from $a$ to $2a+b$ with $`b\in\{-1,0,1\}`$. Among the multipliers, counted with repetition, a fraction at least $1/32$ satisfy

~~~math
               \|a\theta\|\ge1/16
                       \quad\text{whenever }\|\theta\|\ge2^{-r}.        \tag{5}
~~~

The fraction is for each individual $\theta$. To prove this, choose $1024$ independent uniform $u$ in $[1,2)$, and in each list take the nearest integers to $2^j u$ for $0\le j<4r$. These satisfy the recursion. Fix $\theta\in[2^{-r},1/2]$. The law of $2^r u\theta$ modulo one has density at most two because the interval before reduction has length at least one. For a uniform starting point, the events of being in $[3/8,5/8)$ after multiplication by $2^{3l}$, $0\le l<r$, are independent with probability $1/4$, by disjoint triples of binary digits. The chance of fewer than $1024r/8$ visits over all lists for the actual starting points is at most

~~~math
                        2^{1024}\exp(-1024r/32)
~~~

by the density comparison and the binomial lower tail. This permits a union bound over a net of the interval of mesh $2^{-4r-6}$ with both endpoints included. On a visit, rounding the multiplier changes the phase by at most $1/4$. Passing from the net to the full interval costs at most $1/64$ more. This proves (5) by symmetry.

Let $Y$ have the law of $X$. Observe once $`Z_*=Y+X_*`$ and then $Z_a=aY+X_a$ at each entry of these lists, using fresh independent copies of $X$ independent also of $Y$. Let $Z$ be the whole observation. We have

~~~math
                         \mathsf I(Y;Z)\ll r E.                       \tag{6}
~~~

Indeed the entropy given $Y$ is the number of observations times $\mathsf H(X)$. For the first entry in each list, subtract $`aZ_*`$, and for any subsequent entry $2a+b$ subtract $`2Z_a+bZ_*`$. The residuals are combinations of noises with total absolute coefficient at most four. Bound each conditional entropy in the chain rule by the unconditional entropy of its residual and use (4) for those and for $`Z_*`$.

At each $i\in I$, take the observed phases $Z_a x^i/p$ modulo one. By (3), the probability of noise exceeding $1/128$ turns at any one entry is at most $10^{-9}/\sin^2(\pi/128)<1/512$. By independence the chance that more than $1/128$ of all entries exceed this tolerance is at most $e^{-c r}$ for an absolute $c>0$. In the other case the true phase $Yx^i/p$ fits the observations within $1/128$ after multiplication, except on at most this fraction. Any two fitting phases have distance less than $2^{-r}$ by (5), since their combined exceptional fraction is at most $1/64$.

Send extra information for each $i$ recording whether the noise condition failed, and on failure the index of the interval of length $2^{-r}$ containing the true phase in the dyadic partition. The total extra entropy is $O(|I|(1+r)e^{-cr})$ by subadditivity and the binary entropy bound. Thus some fixed observation and extra information leave a set of possible $Y$ of log size at least $\mathsf H(X)-O(r E+|I|(1+r)e^{-cr})$, by conditional entropy. Subtract a fixed member. This gives a set $\mathcal B$ of frequencies with

~~~math
 \boxed{\begin{aligned}
          &\|u x^i/p\|\le 2^{-r}\qquad(u\in\mathcal B,\ i\in I),
          \\ &\log_2(p/|\mathcal B|)\le
             kw/(2n)+O(r E+|I|(1+r)e^{-cr}).
 \end{aligned}}                                                       \tag{7}
~~~

Only sites in $I$ incur the last cost. No union bound over all $n$ positions is needed.

## Converting the phases to a support bound

By translating each alphabet and dropping constants, we can take $|I|\le L$ and $\sum |a_i|\le L$ in every representation. The case $L=0$ is immediate. Take

~~~math
                     r=\lceil C_1\ln(2+L/E)\rceil
~~~

for a sufficiently large absolute constant. Then $L(1+r)e^{-cr}=O(E)$ and $L2^{-r}\le E$. Take the submatrix of the unnormalized prime Fourier matrix with rows indexed by $\mathcal B$ and columns indexed by $V$. Fix one representation per column. With $t_i(u)$ the centered representative of $ux^i/p$ modulo one, the entry is

~~~math
             \exp\left(2\pi\mathrm i\sum_{i\in I}a_i t_i(u)\right).
~~~

The real phase in radians has absolute value at most $2\pi E$. Truncating the exponential series at degree $s=\lceil 100 E\rceil$ gives pointwise error at most $1/2$ by the integral remainder along the imaginary axis and $(s+1)!\ge((s+1)/e)^{s+1}$. The resulting matrix has rank at most

~~~math
                 \binom{|I|+s}{s}
                        \le 2^{O(E\ln(2+L/E))}
~~~

by counting the monomials in the $t_i$. We used $E\gg\sqrt k$ from the [imbalance bound](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#a-saving-even-at-arbitrarily-large-widths).

The original matrix has operator norm at most $\sqrt p$ by orthogonality. Project its columns onto the column space of the approximating matrix. At most a quarter of the squared Frobenius norm is lost by the pointwise error bound. The squared norm retained is at most the approximating rank times $p$. Hence

~~~math
           \tfrac34|\mathcal B|\,|V|\le p\,\binom{|I|+s}s .
~~~

Together with (7) this proves (1) for $w\le n$. For $n<w\le2n$, split into two intervals of width at most $n$ and multiply the bounds, using $L$ on each piece.

## A consequence for the largest separated alphabet

For an integer $B\ge1$ let $d_B(x,n)$ be the largest number of positions among the first $n$ where every sum with digits $0,\ldots,B$ is distinct. With $d=d_B(x,n)$, (1) gives

~~~math
          d\log_2(B+1)\le k/2+O(E\ln(2+Bd/E)).
~~~

In particular $d_1(x,n)\le k/2+O(\Delta k\ln(1/\Delta))$. Indeed the inequality first gives $d_1=O(k)$ by sublinear growth of the logarithm, and one can then substitute this bound. The same reasoning gives

~~~math
       d_B(x,n)\log_2(B+1)\le k/2+O(E\ln(2+B/\Delta))
~~~

for all integers $B$ by $d_B\le d_1$. This even permits growing alphabet sizes with $\Delta\ln B\to0$.

Finally, sampling without replacement gives mean collision probability at most the mean for sampling with replacement. At each frequency the factors $1-s_i$ are nonnegative, and the mean of their products over distinct positions is at most the $k$-th power of their mean by Maclaurin's inequality. One can see this by repeatedly averaging the largest and smallest factors, which increases the elementary symmetric polynomial weakly and converges to equal factors. Integrate over the frequency. The [middle term of (3)](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#a-finite-inequality-for-a-stride) and the definition of $\Delta$ therefore give some $k$ distinct sites with collision entropy at least $(1/2-\Delta)k$. Thus the maximum log support on a set of at most $k$ sites is between $(1/2-\Delta)k$ and $k/2+O(\Delta k\ln(1/\Delta))$. The upper estimate holds even on sites chosen to maximize the support. What is missing for uniform growth is a way to rule out this simultaneous restriction when $k/n\to0$.

## The Laplace transform at every higher precision

For any interval $J_t$ of length $t\le2n$ and every real $z\ge z_0$ we have

~~~math
 \boxed{\displaystyle
   \frac{kt}{2n}-O(E)\le F_z(J_t)
      \le \frac{kt}{2n}+O\!\left(E\ln(2+z/z_0)\right).}              \tag{8}
~~~

This extends the upper estimate from bounded $z/z_0$ to all scales. In particular the cost of multiplying the tilt by a large factor is at most logarithmic in that factor. We use the observations again, keeping track of the mean square error in the original noise at each site.

Take $t\le n$ first. In (3)–(6) use all the sites of $J_t$ with padding as before. Write $v_i=\mathbb E s_i(X)$, so $\sum_{i\in J_t}v_i\ll\Delta n$. For each $i$ the failure probability for a single entry is at most

~~~math
            \rho_i=v_i/\sin^2(\pi/128)\le1/512.
~~~

The probability that more than $1/128$ of the $4096r$ entries fail at $i$ is therefore at most

~~~math
     \binom{4096r}{32r}\rho_i^{32r}
         \le (128e\rho_i)^{32r}\ll v_i e^{-c r}                       \tag{9}
~~~

for an absolute $c>0$, since $128e/512<1$. The factor $v_i$ matters when summed over all sites.

Include another list of observations with multipliers $1,2,\ldots,2^{r-3}$ in successive powers of two, using fresh noises. The bound (6) still holds for the enlarged observation $Z$. Given $Z$, draw an independent second sample $Y'$ from the conditional law of $Y$ and form $W=Y-Y'$. In particular the second sample and its implied noises have the same unconditional joint law as the first sample and its noises. Conditional independence gives

~~~math
 \mathsf H(W)\ge\mathsf H(W\mid Y',Z)=\mathsf H(Y\mid Z)
                \ge\log_2p-kt/(2n)-O(r E).
~~~

At site $i$, except with probability $O(v_i e^{-cr})$ by (9), both phases fit the original lists. Then $`\|W x^i/p\|<2^{-r}`$. Multiplication by $2^{r-3}$ multiplies this distance exactly by $2^{r-3}$. If $N,N'$ are the final noises in the extra list, we have $2^{r-3}W=N'-N$ in the cycle. Each noise has expected squared phase distance at most $v_i/4$ by $`\sin^2(\pi u)\ge4\|u\|^2`$. Using the triangle inequality on the good event and the trivial bound on its complement gives

~~~math
   \mathbb E\|W x^i/p\|^2\ll v_i(4^{-r}+e^{-cr}).
~~~

Consequently $\mathbb E S_{J_t}(W)\ll \Delta n(4^{-r}+e^{-cr})$. The relative entropy with respect to the tilt at $z$ yields

~~~math
        F_z(J_t)\le\log_2 p-\mathsf H(W)
                       +\frac z{\ln2}\mathbb E S_{J_t}(W).
~~~

Choose $r=\lceil C_2\ln(2+z/z_0)\rceil$ with $C_2$ sufficiently large. The last term is $O(E)$ and this proves the upper bound in (8) for $t\le n$. For $n<t\le2n$ split into two intervals and use subadditivity from the [nonnegative correlations](intervals-and-selected-powers-at-the-half-bit-bound.md#positive-correlations-and-the-interval-estimates). The lower bound follows by monotonicity from $z_0$.

## Gaps force large coefficients

Suppose an integer matrix $M$ maps the column of $t$ consecutive powers to $c$ times the column of powers indexed by $I$, modulo $p$, with $c\ne0$. Here $1\le t\le2n$ and $I$ consists of $m$ distinct indices in an interval of length $2n$. With the Euclidean operator norm,

~~~math
       \boxed{\displaystyle
       m-t\ll \Delta n\ln(2+\|M\|_{\rm op}).}                        \tag{10}
~~~

Indeed, represent each input phase by its centered real value. Integrality allows us to apply $M$ to these values before reducing modulo one. Thus

~~~math
      S_I(cu)\le(\pi^2/4)\|M\|_{\rm op}^2 S_{J_t}(u).
~~~

Multiplication by $c$ permutes the frequencies. Use the [lower bound for selected powers](intervals-and-selected-powers-at-the-half-bit-bound.md#the-two-slopes) at $z_0$ and apply (8) on the source,

~~~math
   \frac{km}{2n}-O(E)\le F_{z_0}(I)
       \le F_{z_0(1+(\pi^2/4)\|M\|_{\rm op}^2)}(J_t)
       \le \frac{kt}{2n}+O(E\ln(2+\|M\|_{\rm op})).
~~~

For example, suppose $U,V\in\mathbb Z[T]$ satisfy

~~~math
             U(x)=x^a V(x)\ne0\pmod p,\qquad
             a+\deg V\le n,\qquad g=a-\deg U>0.
~~~

Let $`\|P\|_\infty`$ be the maximum modulus on the unit circle. The [two blocks of shifts](intervals-and-selected-powers-at-the-half-bit-bound.md#gaps-in-a-modular-relation) with $c=V(x)$, $t=a+\deg V$ and $m=t+g$ give

~~~math
         \boxed{\displaystyle
         g\ll\Delta n\ln(2+\|U\|_\infty+\|V\|_\infty).}              \tag{11}
~~~

Thus a fixed fractional gap requires an exponentially large sum of absolute coefficients as $\Delta\to0$. For an inclusion-minimal signed relation supported on $h$ sites in span at most $n$, each partial sum before a gap is nonzero. Apply (11) after translating to start at zero and sum over the $h-1$ gaps. Its span is $O(\Delta n h\ln(2+h))$. A span at least $\eta n$ for fixed $\eta>0$ requires $h\gg_\eta 1/(\Delta\ln(1/\Delta))$, by considering $h\ge1/\Delta$ and $h<1/\Delta$ separately. The estimate permits relations with many closely spaced terms.

## Counting with a sharp cutoff

The following estimate gives the number of frequencies at every smaller radius. For an interval $J_t$ of length $t\le2n$ put

~~~math
 B_a=\{u:S_{J_t}(u)\le a\Delta n\}\qquad(0\lt a\le1).
~~~

Then

~~~math
 \boxed{\displaystyle
     \frac{kt}{2n}-O(E)
       \le\log_2\frac p{|B_a|}
       \le\frac{kt}{2n}+O(E\ln(2+1/a)).}                             \tag{12}
~~~

The first inequality follows by testing at $z_0$. For the second, the part of the Laplace transform at $z$ outside $B_a$ is at most

~~~math
                  e^{-za\Delta n/2}2^{-F_{z/2}(J_t)} .
~~~

Set $z=C_3 z_0 a^{-1}\ln(2+1/a)$ with $C_3$ sufficiently large. By (8), $F_z-F_{z/2}\ll E\ln(2+z/z_0)$, whereas $za\Delta n/(2\ln 2)=(C_3/2)E\ln(2+1/a)$. Thus the excluded part is at most half the transform, proving (12).

In fact only a few singular values of the matrix in (10) are needed. List them as $\sigma_1\ge\sigma_2\ge\cdots$, extending by zeros. For $R=\lceil E\rceil$ we have

~~~math
       \boxed{\displaystyle
       \frac{k(m-t)}{2n}
           \ll\sum_{l=1}^R\ln(2+\sigma_l).}                          \tag{13}
~~~

For any $\lambda\ge1$, take the centered source phase vectors on $B_{1/\lambda^2}$. Their norms are at most $D/\lambda$ with $D=\sqrt{\Delta n}/2$. Project their images under $M$ onto the left singular directions with $\sigma_l>\lambda$. As in the [ellipsoid covering argument](intervals-and-selected-powers-at-the-half-bit-bound.md#representing-many-powers-with-one-denominator) they can be covered by balls of radius $D$ in those directions, numbering at most $\prod_{\sigma_l>\lambda}(3\sigma_l/\lambda)$. In the other directions the norm is already at most $D$. Subtract one fixed member of the largest class. All resulting frequency differences $v$ satisfy $S_I(cv)\le 8\pi^2D^2$, and multiplication by $c$ preserves distinctness. Testing at $z_0$ bounds the number of differences above by $p2^{-km/(2n)+O(E)}$. Compare with (12) divided in cardinality by the covering number to see that

~~~math
       \frac{k(m-t)}{2n}
         \le O(E\ln(2+\lambda))
                 +\sum_{\sigma_l>\lambda}\log_2(3\sigma_l/\lambda).
~~~

Taking $\lambda=\max(1,\sigma_R)$ proves (13).

## All partial sums in a fixed fiber

Take $r$ disjoint intervals $I_j$ of lengths $w_j$ in a common interval of length $2n$. In $I_j$ use any fixed alphabets as in (1), with total range $L_j$, and let $V_j$ be their sets of sums. Put $L=\sum_j L_j$. For each $v\bmod p$ we have

~~~math
  \boxed{\displaystyle
      \log_2\max\left(1,\#\left\{(v_1,\ldots,v_r)\in\prod_j V_j:
                                   \sum_j v_j=v\right\}\right)
         \ll r E\ln\left(2+\frac{L+k}{r E}\right).}                  \tag{14}
~~~

In particular for $L=O(k)$ and $r\Delta\to0$ every total has at most $2^{o(k)}$ possible tuples of partial sums. This counts the tuples themselves, allowing multiple representations inside a block.

For the proof let $I=\bigcup I_j$ have positive size $w$ and draw $\lceil z_0 w\rceil$ positions independently and uniformly from $I$. The mean collision probability of the resulting binary sums is

~~~math
     \mathbb E_u (1-S_I(u)/w)^{\lceil z_0 w\rceil}
          \le 2^{-F_{z_0}(I)}\le 2^{-kw/(2n)+O(E)}.
~~~

Thus some such list has binary image $B$ of size at least $2^{kw/(2n)-O(E)}$. Fix a representation of each $b\in B$ and write $b_j$ for its partial sums. For tuples in the fiber of $v$ the map

~~~math
             ((v_j)_j,b)\longmapsto (v_j+b_j)_j
~~~

is injective. The output total determines $b$ and hence all its chosen partial sums. In each block the enlarged alphabets have total range at most $L_j$ plus the number of draws there. Apply (1), sum the bounds and use concavity of the logarithm, since there are $O(k)$ draws. Dividing by $|B|$ cancels the main terms and proves (14). The case of empty $I$ is immediate.
