# What repeated noisy observations can recover from a slow word

## One word and the auxiliary observations

Let $\theta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Let $B_0,\ldots,B_{j-1}$ be independent fair bits and put

~~~math
         Y=\sum_{i=0}^{j-1} B_i\theta^i,\qquad
         \xi_i=2B_i-1,\qquad
         a_i=\mathbb E\big[\mathbb E(\xi_i\mid Y)^2\big],\qquad
         \bar a_j=\frac1j\sum_{i\lt j}a_i .
~~~

All entropies are in nats. The experiment uses just the partition of the binary words by their sums. Hence all conclusions transfer to a residue $y$ whenever reduction preserves the labeled binary partition at length $j$. We apply this below to the [middle layer of the central binomial test](an-exact-central-binomial-bound-for-the-alternating-sum-on-one-multiplier.md#how-fast-the-threshold-for-equality-can-move).

Define an observation $O_r(i)$ of a bit at position $i$ as follows.

* $O_0(i)$ is empty.
* For $s=1,\ldots,r$ take a fresh word agreeing at $i$ and with all other bits sampled independently. Report its sum. For each of its other positions $\ell$, also report $O_{s-1}(\ell)$ of that fresh bit.

Every call uses independent new randomness. In particular the $r$ branches at a bit are independent conditional on that bit. Use this experiment at each original bit and set

~~~math
            W_r=(O_r(i))_{i\lt j},\qquad h_r=\mathsf H(Y\mid W_r).
~~~

The strongest estimate on the full length of an equality input is the [exponential delay in (11)](#an-exponential-delay-for-the-recursive-observations). It uses a second proof below, based on independent revelations. The first proof works at every length and gives an additive correction to the entropy lower bound on the short word.

The numbers $h_r$ decrease weakly, with $h_0=\mathsf H(Y)$. The direct observations alone consist of $r$ noisy copies per bit. The recursion gives side information about the noise in each copy.

## A lower bound for the remaining entropy

Use the [truncated Gaussian function](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) at the collision parameter,

~~~math
 J(a)=\int_{-1/2}^{1/2} e^{-a z^2}\,dz,\quad
 s(x)=\frac{\pi^2}{e^{2x}-1},\quad
 \Phi(x)=\ln\frac{J(s(x))}{J(s(x)+\pi^2)},\quad
 \Phi(\infty)=-\ln J(\pi^2).
~~~

For any integer $t\ge1$ put

~~~math
   D_t=j\Phi(tH)+\min(j,td)\big(\Phi(\infty)-\Phi(tH)\big).
~~~

**Theorem.** For every $j,t\ge1$,

~~~math
          \boxed{\displaystyle
                     \sum_{r=0}^{t-1} h_r\ge D_t .}                   \tag{1}
~~~

In this inequality and its consequences one may increase $D_t$ to $j\ln2$ if $td\ge j$, or take its maximum with $j(\ln2-(4\pi\mathrm e+2)tH e^{-2tH})$ if $tH\ge1$. In particular, at any $0\le r<t$,

~~~math
         \mathsf I(Y;W_r)\le\frac{t h_0-D_t}{t-r}.                   \tag{2}
~~~

Indeed the sum in (1) is at most $r h_0+(t-r)h_r$. If $H\to0$ and $h_0/j\sim H$, then $W_r$ recovers only $o(h_0)$ information about $Y$ at every depth $r=o(1/H)$. Take $t=2r+2$ and use $\Phi(x)/x\to1$ as $x\downarrow0$.

### A grid with the same bit position on every line

For fixed $j,t$ let $N$ tend to infinity. Give independent fair bits to the $M$ sites of

~~~math
 \mathcal S_N=\left\{z\in[-N,N]^t\cap\mathbb Z^t:
                       0\le u(z)=\sum_{a=1}^t z_a\lt j\right\}.
~~~

On every nonempty coordinate line read the sum with coefficient $\theta^{u(z)}$ at site $z$. A full line has precisely the positions $0,\ldots,j-1$. In each direction there are $M/j+o(M)$ full lines, and all but $o(M)$ sites are at distance more than $2j$ from every face of the box. Indeed for $t\ge2$ we have $M\asymp_{j,t}N^{t-1}$ by choosing the first $t-1$ coordinates in a smaller box and solving for the last one at a fixed level. The sites near any given face number $O_{j,t}(N^{t-2})$ by fixing its coordinate first. For $t=1$ the single line is full and away from the faces for all large $N$.

Reveal the directions in order. For a line in direction $a$ away from the faces, the earlier directions supply the observations $W_{a-1}$ on this line. From each site use the lines in directions $s<a$. From each other site reached on such a line use the directions strictly below $s$, and continue. Every move changes one coordinate by less than $j$ and a path never changes a coordinate twice. Thus all lines used are full. From the displacement of a reached site one recovers the directions used, their order by strict descent, and all move lengths. Distinct starting sites on the original line remain separated in coordinate $a$. Consequently every new bit in the recursion is fresh, with exactly the prescribed sharing at the branch sites. The position of a shared bit is the same on all its lines because it is $u(z)$.

By conditional subadditivity, the entropy of direction $a$ given all preceding directions is at most $(M/j)h_{a-1}+o(M)$. We only need the distribution for one line at a time. Summing gives the upper bound $(M/j)\sum_{r<t}h_r+o(M)$ for the joint entropy.

### The lower bound from simultaneous relations

Write each line reading in the integral power basis of the order $\mathbb Z[\theta]$. This gives one integer matrix with a column per site. Let $P$ be the monic minimal polynomial of $\theta$. For a real column relation $c$ the Laurent polynomial

~~~math
                     R(Z)=\sum_z c_z Z_1^{z_1}\cdots Z_t^{z_t}
~~~

is divisible over the reals by $\prod_{a=1}^t P(Z_a)$. In fact on a fixed line in direction $a$ the coefficients have zero remainder modulo $P$ when read in powers indexed by $u(z)$. Replacing that exponent by $z_a$ merely multiplies by a Laurent monomial in the line variable. This proves divisibility in each direction, and the factors in different variables are coprime.

Order the sites first by increasing $u$ and then lexicographically. A nonzero relation has width at least $td$ in $u$, measured by maximum minus minimum. Indeed these widths add under multiplication by considering the two extreme homogeneous parts, and $P(0)\ne0$. Thus all columns in the first $\min(j,td)$ levels are independent. Each level contains $M/j+o(M)$ sites by counting full lines in one direction. If $td\ge j$ all bits can be recovered from the joint reading, giving the improved bound in (1).

Any relation with last coefficient one has Euclidean norm at least $e^{tH}$. Specialize $Z_a=X^{b_a}$ for positive integers $b_a$ preserving the indicated order on this finite box. For example use a common large weight for the total level plus decreasing powers of a base greater than $2N+1$ for the lexicographic term. No coefficients collide. The specialized polynomial, after clearing negative powers, is monic and divisible by $\prod_a P(X^{b_a})$, of log measure $tH$. Its monic quotient has nonnegative log measure, so Jensen and Parseval give the norm bound.

At a dependent new column $v$, let $G$ be the Gram matrix of the preceding columns in the output space, the sum of their outer products. The least squared norm of a relation ending there with coefficient one is $1+v^{\mathsf T}G^+v$ by least squares. Thus each finite logarithmic charge $\frac12\ln(1+v^{\mathsf T}G^+v)$ is at least $tH$. Independent columns have infinite charge. The [integer-list collision bound (2)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) now gives joint Shannon entropy at least $(M/j)D_t-o(M)$, since Shannon entropy dominates collision entropy. Comparison with the preceding upper bound proves (1).

For the large-$`tH`$ improvement let $\Lambda$ be the integer kernel. Every rank-$`b`$ sublattice has volume at least $e^{btH}$. Put a basis in echelon order of increasing last nonzero positions by integer row operations. Each Gram–Schmidt residual is still a relation, and its last coefficient is an unchanged nonzero integer. Apply the preceding norm bound after division by this coefficient. Consequently $e^{-tH}\Lambda$ is weakly stable, meaning every sublattice has volume at least one. Subtract one fixed word in a joint fiber. The scaled differences are distinct lattice vectors of norm at most $e^{-tH}\sqrt M$. With $x=tH\ge1$, apply the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at variance $1/(8\pi\mathrm e x)$. The log fiber size is at most

~~~math
     M\left(4\pi\mathrm e x e^{-2x}-\ln(1-e^{-2x})\right)
                         \le M(4\pi\mathrm e+2)x e^{-2x}.
~~~

This gives the claimed bound by subtracting from $M\ln2$.

## A positive correction from the individual bit estimates

For $t\ge2$ we have

~~~math
 \boxed{\displaystyle
   \ln|\mathop{\mathrm{supp}}Y|\ge h_0
     \ge \frac{D_t}{t}
          +\frac{t-1}{4}\sum_{i\lt j}\frac{a_i^2}{1+(t-2)a_i}.}          \tag{3}
~~~

To prove this, use just the $r$ direct observations of the bit $i$, denoted by $V_i$. For $r\ge1$ the posterior sign mean based on $V_i$ has second moment at least $r a_i/(1+(r-1)a_i)$. Indeed the $r$ individual posterior means have second moment $a_i$, conditional expectation $a_i\xi_i$ given the bit, and pairwise product expectation $a_i^2$. Regress $\xi_i$ on their sum, using zero if $a_i=0$.

Given $\xi_i$ the variables $Y,V_i$ are independent. If $m,n$ are their respective posterior means for $\xi_i$, the joint density relative to the product law is $1+mn$ by Bayes' rule. Complementing every bit reverses the posterior mean, so under the product law $mn$ has symmetric distribution. Since

~~~math
         \frac{(1+z)\ln(1+z)+(1-z)\ln(1-z)}2\ge z^2/2
                           \qquad (|z|\le1),
~~~

we have $\mathsf I(Y;V_i)\ge r a_i^2/(2(1+(r-1)a_i))$. The groups $V_i$ are independent across $i$ before conditioning on $Y$. Hence

~~~math
       h_0-h_r\ge \mathsf I(Y;(V_i)_i)
                         \ge\sum_i\mathsf I(Y;V_i).
~~~

Sum from $r=1$ to $t-1$, bound the denominators by $1+(t-2)a_i$, and use (1). This proves (3).

### An exponential estimate with the finite length error

Taking $t=2$ gives $\frac1j\sum_i a_i^2\le4(h_0/j-\Phi(2H)/2)$. For $0<x\le1/4$ the [Gaussian truncation formula (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
         0\le x-\Phi(x)\le 5\sqrt{x}\,e^{-\pi^2/(8x)}.
~~~

Indeed $s(x)\ge\pi^2/(3x)$ and $s(x)\ge\pi^2(1/(2x)-1/2)$. The log error is at most $`-\ln\mathop{\mathrm{erf}}(\sqrt{s(x)}/2)\le4 e^{-s(x)/4}/\sqrt{\pi s(x)}`$ by integrating the Gaussian tail. Use also the [embedding count](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) $h_0\le jH+d\ln(5j)$. For $0<H\le1/8$ we obtain

~~~math
 \boxed{\displaystyle
    \bar a_j^2\le\frac1j\sum_{i\lt j} a_i^2
          \le \frac{4d\ln(5j)}{j}
                    +10\sqrt{2H}\,e^{-\pi^2/(16H)} .}                \tag{4}
~~~

Thus the mean squared posterior sign bias has an exponentially small term in $1/H$. A length correction is necessary in general. The orthogonal projection of the independent signs onto the row space of the power-basis matrix is determined by the sum. Its expected squared norm is the rank $\min(j,d)$, giving $\bar a_j\ge\min(1,d/j)$.

## At equality in the central binomial bound

Use the [central binomial experiment](an-exact-central-binomial-bound-for-the-alternating-sum-on-one-multiplier.md#a-finite-test-using-subsets-of-prime-strides), and suppose its signed maximum is attained with value $B_k$ at the input $(p,x)$. Write $u_L=(\ln2)/L$, $j=k^2$ and $y=x^{m_I}$. By the [common word at equality](an-exact-central-binomial-bound-for-the-alternating-sum-on-one-multiplier.md#how-fast-the-threshold-for-equality-can-move),

~~~math
           \frac{\ln|S_j(y)|}{j}\lt u_L .
~~~

The [finite inverse bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit $\theta$ reducing to $y$, with $d\le j/40$ and $H<u_L$. Its labeled binary partition at $j$ transfers by the integral norm. Thus (3) implies the necessary inequality on the actual short word

~~~math
      \frac{D_t}{tj}+
       \frac{t-1}{4j}\sum_{i\lt j}\frac{a_i^2}{1+(t-2)a_i}\lt u_L
                    \qquad(t\ge2).                                    \tag{5}
~~~

One may also observe the same $y$ on the full $n=v^4$ sites in the original prime. No new choice of multiplier or prime is required. Every nonzero signed word there has log absolute norm at most $d\ln n+nH<\ln p$ for large $k$. Hence (4) applies with $j$ replaced by $n$. Uniformly over the equality inputs and $L\ge68$,

~~~math
       \boxed{\displaystyle
        \bar a_n\le 4 H^{1/4}e^{-\pi^2/(32H)}
                    \le 4u_L^{1/4}e^{-\pi^2/(32u_L)} .}               \tag{6}
~~~

Indeed the [degree lower bound](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums) gives $1/H=O((\ln k)^3)$ since $d\le k^2$. Also $\ln n\sim16k\ln k$, so the length term in (4) is $o(\sqrt H e^{-\pi^2/(16H)})$, and $10\sqrt2<16$.

The recursive observations themselves satisfy, at this same full length and for $1\le r\le1/(8u_L)$,

~~~math
        \frac{\mathsf I(Y;W_r)}{\mathsf H(Y)}
             \le \frac{21}{\sqrt{2r u_L}}
                    \exp\left(-\frac{\pi^2}{16r u_L}\right).
~~~

In fact set $t=2r$ in (2). The packing and truncation estimates give $h_0\le nH+d\ln(5n)$ and $h_0\ge n\Phi(H)\ge nH/2$. Thus the ratio is at most

~~~math
    \frac{4d\ln(5n)}{nH}+20 f_*(tH),\qquad
            f_*(z)=z^{-1/2}e^{-\pi^2/(8z)} .
~~~

The first term is $`o(f_*(2H))`$ by the same degree bound, and $`f_*`$ increases on $(0,1/4]$. This gives an exponential estimate in $L/r$ for the fraction recovered.

For a consequence entirely on the prime cycle, let $f$ be the probability mass function of the fair $n$-site sum at $y$. From zero run the walk that stays put with probability $1/2$ and otherwise adds a uniformly sampled signed power $\pm y^i$, $0\le i<n$. After $s$ steps call its position $Z_s$. Then

~~~math
   \mathbb E\sum_z\min(f(z),f(z+Z_s))
       \ge 1-\sqrt{1-(1-\bar a_n/2)^{2s}}
       \ge 1-2u_L^{1/8}
            \quad\text{for }s\le \exp\left(\frac{\pi^2 L}{32\ln2}\right).
~~~

For the first inequality put $g=\sqrt f$, translated by $T_z$, and let $K$ be the one-step averaging operator. The conditional laws of the sum given the two values of bit $i$ are translates by $y^i$ of one another. Their affinity (the sum of the square roots of corresponding mass products) is $\mathbb E\sqrt{1-\mathbb E[\xi_i\mid Y]^2}\ge1-a_i$. Convolution of both laws with an independent copy of the bit contribution gives $f$ and its translate and can only increase affinity by Cauchy–Schwarz. Thus $\langle g,Kg\rangle\ge1-\bar a_n/2$. The lazy symmetric operator has spectrum in $[0,1]$, so

~~~math
       \mathbb E\langle g,T_{Z_s}g\rangle
          =\langle g,K^sg\rangle\ge(1-\bar a_n/2)^s .
~~~

Total variation is at most the square root of one minus squared affinity, by Cauchy–Schwarz on the difference of squares. Jensen's inequality gives the first bound, then (6) and $1-(1-x)^{2s}\le2sx$ give the second.

This requires overlap close to one at exponentially many steps as $L$ grows. The short-word inequality (5) and the overlap requirement do not exclude equality for arbitrarily large $L$.

## What can be decoded at finite depth

There is a distinction between recovery on every outcome and recovery with high probability.

**Unavoidable ambiguity.** Suppose two words giving the same sum differ on a set of $b$ sites containing $i$. Then

~~~math
       h_r\ge\mathsf H(B_i\mid O_r(i))\ge 2^{1-b^r}\ln2
                      \qquad (r\ge0).                                 \tag{7}
~~~

For the first inequality reveal the other original bits as well as $W_r$. The total distinguishes the two possible remaining bits and the other observations furnish no information on this bit. For the second, consider the two laws of $O_r(i)$ conditional on opposite bit values. Couple the fresh words in each branch. On the $b-1$ other differing sites require the prescribed patterns of the two words, an event of probability $2^{1-b}$ using complementary fair bits there. Couple the outside bits identically. The two fresh totals then agree, regardless of the outside bits. At each other differing site use the same coupling recursively. This works starting from any of the $b$ differing sites, interchanging the two patterns when needed.

With $p_0=1$, the probability of identical observations is at least

~~~math
              p_r=\prod_{s=1}^r \left(2^{1-b}p_{s-1}^{\,b-1}\right)
                             =2^{1-b^r}.
~~~

Thus the two conditional laws have overlap at least $p_r$. With a fair prior the conditional entropy is at least this overlap times $\ln2$ by concavity of binary entropy. This proves (7). In particular a collision prevents deterministic decoding of the total from the observations alone at every finite depth. Conversely if all sums are distinct the first direct copy at each bit determines that bit.

For example take $\theta=(1+\sqrt5)/2$ at length three. The only collision is between the words $110$ and $001$, writing the coefficient of $1$ first. Equality holds in the second inequality of (7) for $b=3$. In fact the observation at any bit reveals that bit or leaves a fair posterior. With $p$ the probability of the latter at depth $r-1$, the new branch is ambiguous precisely when the fresh word is in the colliding pair and both other bits remain ambiguous. This has conditional probability $p^2/4$ for either target value. All previous branches must also be ambiguous, giving $p^3/4$ for depth $r$ and hence $2^{1-3^r}$ by induction. This example checks the observation mechanism outside the small-measure regime.

**A uniform high-probability decoder.** For $0<\epsilon<1$ put $\delta=\min(1/(48j^2),\epsilon/j)$. There is a deterministic function of $W_r$ recovering the entire original word with probability at least $1-\epsilon$ whenever

~~~math
                         r\ge j+384j\ln(1/\delta).                    \tag{8}
~~~

This bounds depth. The observations at that depth can contain many more than $r$ sums.

Fix one complex embedding and write $c_i$ for the image of $\theta^i$. The observed sum supplies $\sum_i c_i\xi_i$ by centering and doubling. In the prime version use the labeled partition to choose any native representative. With $C=\max_i|c_i|$ put the indices into bins

~~~math
          E_l=\{i: 2^{-l-1}C<|c_i|\le2^{-l}C\}\qquad(l\ge0).
~~~

Process nonempty bins in increasing order. For bin $l$ reserve the next $b_l$ consecutive branch indices, where

~~~math
  V_l=4\sum_{g\ge l}4^{l-g}|E_g|,\qquad R_l=1+2\sqrt{V_l},\qquad
  b_l=\lceil72V_l\ln(1/\delta)\rceil .
~~~

Since $\sum_l V_l\le16j/3$, the reserved indices fit within (8). We show by induction that a bit in bin $l$ can be estimated with error at most $\delta$ conditional on either value, using its own observation through the end of this bin's indices.

For a target $i\in E_l$, use each reserved branch separately. In its fresh sum subtract the contributions of the earlier bins, using their inductive estimates from the side observations. These are available because the branch index $s$ supplies depth $s-1$. Divide by $c_i$, take the real part and clip to $[-R_l,R_l]$. If the earlier bits were subtracted exactly, the unclipped result would be $\xi_i+Z$ with symmetric noise of variance at most $V_l$, by the ratios of coefficient magnitudes. The ideal clipped result has conditional mean of the required sign and magnitude at least $3/4$. Indeed average over $Z$ and $-Z$. With $|Z|\le2\sqrt{V_l}$ the signed average is one, elsewhere it is nonnegative, and Chebyshev gives the probability bound.

The actual conditional mean differs by at most $2R_l j\delta$ by a union bound on errors. This is at most $1/4$ since $V_l\le4j$ and $\delta\le1/(48j^2)$. Conditional on the target bit the branches are independent. Use the sign of the average, breaking ties arbitrarily. Hoeffding's inequality bounds the error by $\exp(-b_l/(8R_l^2))\le\delta$ because $R_l^2\le9V_l$ on a nonempty bin. This completes the induction. A union bound over the original bits proves (8).

## An exponential delay for the recursive observations

A sharper estimate follows by comparing a conditional observation with revealing its bit at random. This section uses the same observations $W_r$, but no grid. It also improves the individual bit estimate (6).

Let $N$ be the length of a word, $0<H\le u=(\ln2)/68$, and $1\le m\le N$. Define

~~~math
      \Psi(H)=H^{-1/2}\exp\left(-\frac{\pi^2}{8H}\right),
     \qquad A_m=100\Psi(H)+\frac{d\ln(5m)}{mH}.
~~~

Write $p_{r,i}=\mathsf I(B_i;O_r(i))$, using the word of length $N$ throughout the recursion.

**Theorem.** For $r A_m\le H/2$,

~~~math
 \begin{aligned}
        p_{r,i}&\le r A_m
                   &&\big(\min(i,N-1-i)\ge rm\big),
        \\ \frac{\mathsf I(Y;W_r)}{\mathsf H(Y)}
          &\le 200\Psi(H)+\frac{2d\ln(5N)}{NH}+\frac{4rm}{N}.
 \end{aligned}                                                       \tag{9}
~~~

For the first direct observation we have the stronger uniform estimate

~~~math
             \frac1N\sum_{i\lt N}a_i\le 2 A_N .                           \tag{10}
~~~

Also $a_i\le 2 A_m$ at each individual position with $\min(i,N-1-i)\ge m-1$.

At the full length $N=n=v^4$ of the equality inputs in (6), take $m=\lfloor\sqrt N\rfloor$. Then for all sufficiently large $k$, uniformly in the inputs,

~~~math
 \boxed{\begin{aligned}
   \bar a_N&\le 202\Psi(H),
   \\ \frac{\mathsf I(Y;W_r)}{\mathsf H(Y)}
      &\le 201\Psi(H)
       &&\left(0\le r\le \frac{H^{3/2}}{202}
                                 \exp\left(\frac{\pi^2}{8H}\right)\right).
 \end{aligned}}                                                       \tag{11}
~~~

Indeed $\ln N\sim16k\ln k$, $d\le k^2$ and $1/H=O((\ln k)^3)$ as above. Thus $A_m,A_N\le101\Psi(H)$ and the other two error terms in (9) together are $o(\Psi(H))$ uniformly through this range. This is a bound on the information in a specific recursively generated observation. The number of word sums it contains can grow very quickly with $r$.

### Entropy after independently revealing bits

Use a word of any length $b$. Reveal each bit independently with probability $s$, including the reveal locations in the output. Let $F_b(s)$ be the conditional entropy of the total given this output. We claim that for $0\le s\le 2H$,

~~~math
      bH(1-100\Psi(H))\le F_b(s)\le bH+d\ln(5b).                      \tag{12}
~~~

The upper estimate is the packing bound. For the lower estimate, the mean conditional collision probability of the total equals

~~~math
       \int_{\mathbb T^d}\prod_{i\lt b}
          \left(1-(1-s)\sin^2(\pi v_i^{\mathsf T}z)\right)\,dz ,
~~~

where $v_i$ is the integral column of $\theta^i$. This follows by Fourier inversion for the unreported bits, then independent averaging of the mask.

For $0\le s\le e^{-\pi^2/4}$ and $0\le x\le\pi/2$,

~~~math
           1-(1-s)\sin^2x\le e^{-(1-s)x^2}.
~~~

In fact the derivative of $-\ln(1-(1-s)\sin^2x)-(1-s)x^2$ has the sign of

~~~math
        1-s-\frac{x-\sin x\cos x}{x\sin^2x}
              =1-s-2\int_0^1 \left(\frac{\sin(tx)}{\sin x}\right)^2dt .
~~~

The integral increases with $x$ since $u\cot u$ decreases. The minimum of the difference is therefore at an endpoint, and both endpoint values are nonnegative. Use a limit at $s=0$. We have $2H<e^{-\pi^2/4}$.

Apply the [integer-list Gaussian comparison (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) with $c=(1-2H)\pi^2$. Each charge is at least $H$. The integral is at most $\exp(-b\Phi_c(H))$. Averaging conditional Shannon entropies and using Jensen gives $F_b(s)\ge b\Phi_c(H)$. With $S=c/(e^{2H}-1)$,

~~~math
   S\ge \pi^2(1/(2H)-3/2)\ge\pi^2/(3H),\qquad
   H-\Phi_c(H)\le\frac{4e^{-S/4}}{\sqrt{\pi S}}\le 100H\Psi(H).
~~~

The first inequality follows from $\coth H\ge 1/H$ and the second estimate uses the same Gaussian tail integral as in (4). This proves (12).

Let $J_{b,i}(s)$ denote the mutual information of bit $i$ with the total given the independently revealed bits **other than** $i$. Differentiating the finite mask expectation gives $-F_b'(s)=\sum_i J_{b,i}(s)$. Each term increases weakly with $s$, since the side observations alone are independent of the bit and a lower reveal probability is obtained by thinning. Consequently

~~~math
            \frac1b\sum_i J_{b,i}(H)
              \le\frac{F_b(H)-F_b(2H)}{bH}\le A_b .                   \tag{13}
~~~

For a fair sign, the squared posterior mean averaged over an observation is at most twice the mutual information, by the binary entropy inequality used in (3). Taking $b=N$ in (13) and using $J_{N,i}(0)\le J_{N,i}(H)$ proves (10).

### Comparing one bit channel with partial revelation

Suppose a fair bit $B$ is observed through a channel symmetric under complement, which means there is an involution of its outputs exchanging the conditional laws. Put $a=\mathbb E[\mathbb E(2B-1\mid O)^2]$. For variables $D,E$ independent of the channel randomness conditional on $B$, we have

~~~math
                \mathsf I(D;O\mid E)\le a\,\mathsf I(D;B\mid E).       \tag{14}
~~~

The right side is exactly the conditional information furnished by independently revealing $B$ with probability $a$.

To prove this, group outputs in orbits of the involution. The orbit label is independent of $B,D,E$. Given that label the channel is a symmetric binary channel of reliability $\rho\in[0,1]$, after labeling the two outcomes suitably. A singleton orbit has reliability zero. The mean of $\rho^2$ is $a$. For a fixed reliability the map on input probabilities is $T(t)=1/2+\rho(t-1/2)$. If $h$ is binary entropy, then $\rho^2 h(t)-h(T(t))$ is concave, since $T(t)(1-T(t))\ge t(1-t)$. Apply Jensen conditionally to the input probabilities given $(D,E)$ at fixed $E$. The resulting entropy difference proves (14) for fixed reliability, then average. This proof allows the bit given $E$ to be biased.

Every channel $O_r(i)$ is symmetric, by complementing the fresh words and all their descendants. We can replace these channels one at a time by independent revelations with probabilities at least their squared posterior means, using (14) with all the other outputs included in $E$. This can only increase the conditional mutual information conveyed by the channel being replaced.

### The induction on interior positions

The recursive definition gives the exact increment

~~~math
          p_{r+1,i}-p_{r,i}=\mathsf I(B_i;Y\mid W_r).                \tag{15}
~~~

Indeed the new branch is a fresh word with side observations of depth $r$ at the other sites. The earlier branches at $i$ are independent of that fresh word conditional on $B_i$. The side observations at the other sites alone are independent of the bit and the earlier branches at $i$. Thus the only additional information comes from the fresh total, with exactly the joint law on the right.

Suppose the first estimate of (9) holds at depth $r$ and $rA_m\le H/2$. At distance at least $(r+1)m$ from the two ends choose any of the $m$ windows of length $m$ containing $i$. All their sites obey the induction hypothesis. In (15) we can first omit $O_r(i)$ from the conditioning to give an upper bound. Given $B_i$ that observation is independent of all the other variables, so the conditional entropy of $Y$ given $B_i$ does not change. Next reveal the bits outside the window. They are independent of $B_i$ together with the other side observations, so this also only increases the bound. Remove their known contributions and rescale to the ordinary length-$`m`$ word.

At each remaining site $\ell\ne i$ the squared posterior mean of its observation is at most $2p_{r,\ell}\le H$. Apply (14) with $D=B_i$ and $E$ consisting of the window total and the other side outputs. Since the side outputs alone are independent of $B_i$, this bounds the increment by $J_{m,l}(H)$ where $l$ is the offset of $i$ in the chosen window. Every offset is possible. Averaging and (13) bound the increment by $A_m$. Starting at $p_{0,i}=0$ gives the first assertion of (9). At the first step distance $m-1$ also suffices, giving the individual bound after (10).

For the second assertion of (9), reveal the outside $2rm$ bits if $2rm<N$. Apply (14) to the channels on the remaining interval, now with $D$ the total, replacing them by revelations with probability $H$. Thus $h_r\ge F_{N-2rm}(H)$. If the interval is empty use $h_r\ge0$. Subtract from $h_0\le NH+d\ln(5N)$ and divide by $h_0\ge NH/2$ from (12). This proves (9).

In particular the random walk overlap bound above also holds with the lower bound $1-\sqrt{202s\Psi(H)}$ at the full length in (11). For any fixed $c<\pi^2/8$ the mean overlap tends to one through $s\le e^{c/H}$ steps as $H\to0$ on those inputs. A contradictory upper bound on the overlap or a faster reconstruction estimate would have to hold on the same inputs. Neither is proved here.
