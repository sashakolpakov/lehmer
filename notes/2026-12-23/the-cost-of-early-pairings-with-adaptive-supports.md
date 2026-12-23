# The cost of early pairings with adaptive supports

## The test and the two leading terms

At length $N$ take all odd $N$-bit primes $p$ and multipliers $x$ of order at least $N$. Write $`V=\{0,\ldots,N-1\}`$, $i=\lfloor N/2\rfloor$, $n=N-1$, and set

~~~math
   s_x=\frac1N\ln\#\left\{\sum_{j\in A} x^j:A\subseteq V\right\},
   \qquad s=s_N=\min_{p,x}s_x,\qquad q=s^{1/5},\qquad
   \lambda=\min(1/256,q^4).
~~~

Use the [permutation experiment with freely chosen supports](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#one-integer-from-a-permutation), changing only the allowed number of supports to $2^{\lfloor\lambda b\rfloor}$. More explicitly, use one uniform permutation of the $n$ sites off $i$. For each integer $1\le b\le n$ use the first $K=\lfloor n/b\rfloor$ disjoint blocks of size $b$. A block $J$ passes at $(p,x)$ if at least half its binary words $u$ admit an injective pairing to words $v$ with

~~~math
       \sum_{j\in J}(u_j-v_j)x^j=x^i\bmod p,\qquad
       |\{j:u_j\ne v_j\}|\ge b/3.
~~~

There must be at most $2^{\lfloor\lambda b\rfloor}$ different supports $`\{j:u_j\ne v_j\}`$ in the pairing. These may be chosen after seeing $J$, separately in each block. Let $`P_{N,b}`$ be the probability that some **single** input passes on at least half the blocks. Let $`B_N`$ be the first such size with default $N$ and use $`a_N=\mathbb E\,2^{-B_N}`$ throughout this note.

For $`h_m`$ the least log Mahler measure of a nontorsion unit of degree at most $m$, put

~~~math
   h=h_N,\qquad h^+=h_{\lfloor N/\ln^6 N\rfloor},
   \qquad \eta=q^{6/5},\qquad b_*=\frac{Nq}{3\ln2}.
~~~

**Theorem.** Work along any lengths with

~~~math
                      s\to0,\qquad h^+/h=1+o(\eta).                    \tag{1}
~~~

For $`\Delta=1-b/b_*`$, uniformly for $0\le\Delta\le Cq$ for each fixed $C$,

~~~math
               \boxed{\displaystyle
          \ln P_{N,b}=-N\Delta^2/8+o(Nq^2).}                         \tag{2}
~~~

Consequently

~~~math
              \boxed{\displaystyle
           -\frac{\ln a_N}{N}=\frac q3-\frac{2q^2}{9}+o(q^2).}        \tag{3}
~~~

The second term comes from the probability of an atypical partition. It matters at the spatial scale of the [binomial mean](#the-binomial-mean). The factor $1/3$ reflects the minimum size of a support. We can attain this factor by matching close to complements on only part of each block. A space of random balanced changes would typically use about half the positions in that part.

Under failure of uniform exponential growth the hypotheses (1) hold on all but $O(R^{3/4}\ln^2(2R))$ of the first $R$ dyadic scales, in the sense made precise below. The theorem is for the displayed variable budget. It does not give the same constants for the budget fixed at $2^{\lfloor b/256\rfloor}$.

## Rate bounds and reduction

Use the [comparison of the three ordinary rates](a-sharp-threshold-for-many-disjoint-coset-matchings.md#comparing-the-three-ordinary-rates). In particular $h\gg(\ln\ln N/\ln N)^3$ and

~~~math
         h\le s+\exp(-c\ln(1/s)/s),\qquad
         s\le h^++O(\ln^{-5}N).
~~~

Thus $s,h,h^+$ agree to relative error $o(\eta)$ under (1). We will also use

~~~math
             \ln^{-5}N=o(s\eta^2),\qquad q^{-1}=N^{o(1)}.             \tag{4}
~~~

For the lower bound in (2), fix a unit $\alpha$ attaining $h^+$ of degree $d\le N/\ln^6N$. The [degree-one prime comparison](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) supplies an eligible reduction at this same bit length, since $d\ln(2d)=o(N)$ and $`2^d\exp(Nh^+)<p`$. All pairs constructed at $\alpha$ work at the reduction. On any $m$ consecutive sites the ordinary log support at $\alpha$ is at most

~~~math
                         mh^++d\ln(1+2N)
~~~

by the embedding packing argument in that rate comparison. On a union of at most two intervals use $mh^++2d\ln(1+2N)$, with $m$ the total length, by giving the two readings separately.

For the upper bound apply the [block exposure estimate (3)](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#exposing-a-chosen-collection-of-blocks-first). Since $\lambda\le1/256$, the probability of passing at any input whose dissociated dimension exceeds $`C_0 b`$ is at most $e^{-cN}$, for a sufficiently large absolute $`C_0`$, including the union over inputs. Here and in the upper bound we use $`b\le b_*=o(N)`$. The unconditional dimension estimate $`m_*(N)\gg Nh`$ in the rate comparison thus lets us suppose $b\gg Nh$. At every remaining input the [binary Sauer bound](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) gives $`s_x\ll q\ln(1/q)`$. The [common lift](large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length) supplies a unit $\beta$ reducing to $x$, of degree at most $N$ and log measure

~~~math
                         h\le H\ll q\ln(1/q).
~~~

By the fiber estimate in the proof of (5) there, each binary fiber at $x$ gives at most $\exp(Nq^{20})$ values at $\beta$ for small enough $q$, also on every sublist by padding.

## A small set determining where the changes can lie

Write $t=\lfloor\lambda b\rfloor$. In a passing block some support $A$ is used on at least $2^{-t-1}$ of the entire source cube. For this support the source bits on $A$ satisfy

~~~math
                  2\sum_{j\in A}u_jx^j=x^i+\sum_{j\in A}x^j.
~~~

Thus the largest atom on $A$ at $\beta$ is at least $e^{-T}$, where

~~~math
                   T=(t+1)\ln2+Nq^{20}.
~~~

The lifts needed here form a set of cardinality $\exp(o(Nq^2))$. Indeed removing positions only increases the peak, so every subset of $A$ of size $\lfloor T/\ln2\rfloor+1$ has a binary collision at $\beta$. Such a subset exists since $`|A|\ge b/3`$ and $T=O(b\lambda)$. A nonzero signed polynomial on the $N$ positions of cost $O(b\lambda)=O(Ns)$ therefore vanishes at $\beta$. Count the supports by the binomial bound, multiply by the number of sign choices and by $N$ for the roots. This gives log count $O(Ns\ln(1/s)+\ln N)=o(Nq^2)$.

Take a Haar character $\chi$ of the additive group $\mathbb Z[\beta]$. For $j\in V$ put $`f_j=|1+\chi(\beta^j)|/2`$, and write

~~~math
                E(U)=-\ln\int\prod_{j\in U}f_j\,d\chi .
~~~

Fourier inversion gives $E(A)\le T$. Set $\tau=q^{5/4}$. Starting with the empty set, add sites of $A$ while some available one raises $E$ by more than $\tau$. Since the cost is nondecreasing, the resulting set $U$ has at most $T/\tau$ sites. Every remaining site of $A$ is in

~~~math
              D(U)=\{j\in V\setminus U:
                         E(U\cup\{j\})-E(U)\le\tau\}.
~~~

We claim

~~~math
                         |D(U)|\le (1+o(q))T/H.                         \tag{5}
~~~

In the probability measure proportional to $`\prod_{j\in U}f_j`$, each $j\in D(U)$ has mean $`1-f_j`$ at most $\tau$, since its mean $`f_j`$ is at least $e^{-\tau}$. Put $`\rho=C_1 H\ln(1/q)`$ with $`C_1`$ sufficiently large and fixed, so $`\rho<1/2`$ eventually. Inserting the product on $U$ and applying Jensen to the logarithms of the other factors gives

~~~math
       \int\prod_{j\in D(U)}(1-\rho+\rho f_j)\,d\chi
                       \ge \exp(-E(U)-2\rho\tau |D(U)|).
~~~

On the other hand the [weighted binary atom proof (1) and (3)](weighted-binary-atoms-after-revealing-the-mask.md#rescaling-the-phase-comparison) gives the upper bound

~~~math
                  \exp\big(-(1-C e^{-c\rho/H})H|D(U)|\big)
~~~

on this same integral. Indeed before taking Fourier absolute values as a bound on the peak, the argument estimates the product of the averaged absolute characteristic functions. Here the retention probability is $\rho$, the digit is fair, the weights are one and the parameter called $K$ there is $4/\rho$. Equivalently the product is bounded pointwise by the Gaussian integrand used in that proof before splitting into lists. Since $C e^{-c\rho/H}=o(q)$ and $\rho\tau/H=o(q)$, comparison gives (5).

## Simultaneous occupancy in disjoint blocks

For $l=\lfloor K/2\rfloor$ prescribe $l$ passing blocks. In each prescribe the **slots** used by $U$ in the permutation, and then expose the images of all those slots. The cost of all choices of blocks and slots has logarithm

~~~math
           O(K+N(\lambda/\tau)\ln(\tau/\lambda))=o(Nq^2)
~~~

since $K=O(1/h)$ and $\lambda/\tau=q^{11/4}$. The actual site labels on the exposed slots are averaged, with no union over those labels. Discard histories on which some prescribed set has cost above $T$. Conditional on the others, the remaining sites are still in uniform order. Write $n'$ for their number and $`b_a`$ for the remaining slots in prescribed block $a$. Put $`p_a`$ equal to the fraction of remaining sites in $`D(U_a)`$, where $`U_a`$ is the exposed set for that block. By (5),

~~~math
       n'=N(1-o(q)),\qquad b_a=b(1-o(q)),\qquad
       p_a\le\frac{1-\Delta}{3}+o(q).
~~~

Here $T\le\lambda b\ln2+O(1+Nq^{20})$, $H\ge h=s(1+o(q))$, and $`\lambda b_*\ln2=Ns/3`$. Each block needs at least $`b/3-|U_a|`$ hits in its indicated set.

Give the remaining sites independent labels $a$ of probabilities $`b_a/n'`$, with all unused probability on one additional label. Conditioning on the prescribed counts gives the required uniform disjoint blocks. This costs a factor at most $(n'+1)^l$ since the binomial count of each successive label, conditional on preceding correct counts, has an integer mean and a mode at that mean. The log cost is $o(Nq^2)$.

Let $Z$ sum the following contributions over sites. A site with prescribed label $a$ contributes its indicator of membership in $`D(U_a)`$ minus $`p_a`$. Other sites contribute zero. Under independent labels the total has mean zero, and

~~~math
          \mathop{\mathrm{Var}}Z\le\sum_a b_a p_a(1-p_a)
                                    \le N(1/9+o(1)),
~~~

using $lb\le n/2$. For $\Delta=O(q)$ the required total is at least

~~~math
             \sum_a (b/3-|U_a|-b_a p_a)
                               \ge N(\Delta/6-o(q)),
~~~

since $lb=N/2+O(b+1)$. At $\theta=3\Delta/2$, the log moment generating function of $Z$ is bounded by $`\theta^2\mathop{\mathrm{Var}}Z/2+O(N\theta^3)`$ by Taylor expansion of the centered bounded summands. Markov's inequality now gives

~~~math
                         \ln P_{N,b}\le -N\Delta^2/8+o(Nq^2).
~~~

This includes the choices of lifts, blocks and slots above. We will also use, with an absolute $c>0$,

~~~math
                 P_{N,b}\le \exp(-cN\Delta^2)
                     \qquad(q\le\Delta\le1).                          \tag{6}
~~~

Indeed the required total is at least $c'N\Delta$ there for large $N$, because $lb\ge n/6$ and the other losses per slot are $o(q)$. The bounded-summand estimate with a sufficiently small constant times $\Delta$ in place of $\theta$ gives (6), absorbing the same $o(Nq^2)$ log costs.

## Pairing near complements with a short list of masks

Use binary addition in this section. Suppose $`0<\eta<1/4`$ and $1\le L=o(\eta^2 m)$ as $m$ grows. There exists a list $\mathcal L$ of $m$-bit masks with

~~~math
     \max_{\ell\in\mathcal L}|\ell|\le 2\eta m,\qquad
     \ln|\mathcal L|\ll L/\eta+\ln(2m),                               \tag{7}
~~~

where the first bars denote Hamming weight. For **any** two probability laws on the cube with densities at most $e^L$ relative to uniform, there is a partial coupling of mass at least $0.99$ supported on

~~~math
                   u+v=\mathbf1+\ell,\qquad \ell\in\mathcal L.
~~~

Here a partial coupling has marginals bounded by the two given laws.

First let $X$ be uniform and $Y$ be obtained by flipping its bits independently with probability $\eta$. Put $`p_0=2\eta`$ and $`r=1-p_0`$. For nonnegative functions on the cube,

~~~math
      \mathbb E f(X)g(Y)\ge
      (\mathbb E f^{p_0})^{1/p_0}(\mathbb E g^{p_0})^{1/p_0}.           \tag{8}
~~~

To check this on one bit write the two functions as $a\pm b$ and $c\pm d$. Then $`ac+rbd\ge ac-r|bd|\ge\sqrt{(a^2-rb^2)(c^2-rd^2)}`$ by squaring. Each square root factor bounds the corresponding power mean since for $0\le x\le1$,

~~~math
       \frac{(1+x)^{p_0}+(1-x)^{p_0}}2\le (1-rx^2)^{p_0/2}.
~~~

Indeed expand both sides as one minus a series in positive powers of $x^2$. Their first coefficients agree. The ratios of each next coefficient to its predecessor, on the left divided by that on the right, equal $`(1-p_0/(2j+1))/r\ge1`$ from degree $j$ to $j+1$ in $x^2$ for $j\ge1$. Use continuity at one. Apply the one-bit estimate conditionally on all other pairs of bits, then induct on the remaining coordinates with the resulting power means to obtain (8).

Any two sets of uniform density at least $e^{-L}/100$ therefore have joint probability in (8) at least

~~~math
                        d_0=\exp(-(L+\ln100)/\eta).
~~~

Replace masks of more than $2\eta m$ flips by zero. This changes the probability by at most $`\exp(-c\eta m)=o(d_0)`$ by a binomial tail bound. Sample $`\lceil C(m+1)d_0^{-2}\rceil`$ independent masks from the modified law for a sufficiently large absolute $C$. By the bounded-variable tail inequality and a union bound, some such sample approximates the modified mean of every one of the $2^m$ binary characters to within $`d_0/4`$. These means are the eigenvalues of convolution by the law on an orthonormal character basis. Thus the empirical convolution differs from the modified one in $L^2$ operator norm by at most $`d_0/4`$, so the probability for any pair of sets as above remains positive. This gives the list (7).

Complementing the second set now gives an allowed edge between any two sets of measure at least $0.01$ for the respective laws. By the flow cut theorem this suffices. In the bipartite network with source and sink capacities given by the two laws and infinite capacity on allowed edges, a cut of capacity below $0.99$ would leave a set on the source side of the first cube and one on the sink side of the second, each of measure greater than $0.01$, with no allowed edge.

## Equal sums with many changed positions

Assume $0\le\Delta\le Cq$ and put

~~~math
                w=(1-\Delta)/3-30\eta.
~~~

Let $I$ be a union of at most two intervals off $i$ with $`|I|=\lfloor wN\rfloor`$. Take a uniform sample of

~~~math
                   b_I=(1/3+12\eta)b+O(1)
~~~

sites in $I$. Except with probability $O(1/N)$ there is an injective pairing of at least $0.9$ of the sample words with **equal** sums at $\alpha$, changing at least $b/3$ positions in each pair. The log count of supports used is at most

~~~math
                       wNh^++o(\eta Ns).                              \tag{9}
~~~

To prove this put $`S_I=|I|h^++2d\ln(1+2N)`$, an upper bound on the log count of all sums on $I$. Choose uniformly within the sample a set of $`\lceil 2q^3 |I|\rceil`$ correction sites. These are marginally a uniform subset of $I$ of this size. The other $m$ sampled sites will carry the near-complement changes.

Let $\mu$ be the law of the sum on the correction sites for independent fair bits, with sites fixed. We have

~~~math
           \mathbb E\max_y\mu(y)
                  \le 2\exp\big(-(1-C e^{-c/q^2}) |I|h^+\big).
~~~

Indeed the [weighted binary atom bound (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) gives this without the factor two if the sites are chosen independently with probability $q^3$, since $q^3/h^+\sim q^{-2}$. With probability at least half there are at most the prescribed number of sites. Use prefixes of one uniform order to compare all sizes, since adjoining a bit cannot increase the peak.

Set

~~~math
        L=2d\ln(1+2N)+C' Ns e^{-c/q^2}+5\ln N=o(\eta^2 Ns)
~~~

by (4), taking $C'$ sufficiently large. Markov's inequality gives $`\max_y\mu(y)\le e^{-S_I+L-2\ln N}`$ except with probability $O(1/N)$. This also bounds the probability that the sample admits no such choice of correction sites. Fix a good choice. For a uniform word let $Y$ be the total sum and $U$ the word on the other $m$ sites. The values $y$ with $`\Pr(Y=y)<e^{-S_I}/N`$ have combined probability at most $1/N$. At every remaining $y$ the density of $U$ given $Y=y$ relative to uniform is bounded by $e^L$, since $`\Pr(Y=y\mid U=u)\le\max_z\mu(z)`$. Thus (7) applies, as $Ns=o(m)$.

For the correction bits take their quotient label $Z$ modulo a binary subspace of dimension

~~~math
                   k_I=\left\lceil(S_I+10\ln N)/\ln2\right\rceil.
~~~

It fits because $`k_I=O(Ns)=o(Nq^3)`$. By the [random space estimate (4)](matching-with-a-small-binary-space-of-allowed-changes.md#a-single-random-space-works-for-all-cosets), some such subspace makes the joint law of the correction sum and $Z$ within $N^{-4}$ in total variation of the product of $\mu$ and the uniform quotient law. By independence of the other bits, the law of $(Y,U,Z)$ is then within $N^{-4}$ of the law with the true $(Y,U)$ and an independent uniform $Z$.

In this latter law retain the same $Y$ and $Z$ on both sides. At each retained $y$ and each label apply (7) to two copies of the conditional law of $U$. This gives a partial coupling of mass at least $0.99(1-1/N)$. Trim the marginals to the true law on each side by dropping at most $2N^{-4}$ total mass, since the excess on either side is at most the total variation distance. Lift each triple to uniform words giving that triple. The resulting fractional matching between two copies of the uniform cube gives an injection of at least this fraction by bipartite matching integrality.

Equal quotient labels give at most $`2^{k_I}`$ correction supports. The total log count of supports is therefore at most

~~~math
       k_I\ln2+\ln|\mathcal L|\le S_I+O(L/\eta+\ln N)
                                  \le wNh^++o(\eta Ns).
~~~

Each pair changes at least $m(1-2\eta)\ge b/3$ sites as $Nq^3/b=O(q^2)=o(\eta)$. This proves (9).

## Adding the target

Take an interval $`I_0`$ of length $\lfloor\eta N\rfloor$ centered as closely as possible at $i$, disjoint from $I$. Put $`S_0=\eta Nh^++d\ln(1+2N)`$. On a uniform sample of $`b_0'=\eta b+O(1)`$ sites in $`I_0`$ off $i$, the expected total variation distance of the sum law at $\alpha$ to its translate by $\alpha^i$ is

~~~math
                       O(\sqrt{S_0/b_0'})=O(q^2).
~~~

This is the [entropy increment estimate (3)](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#small-joint-support-and-all-targets) applied to the single reading on $`I_0`$. Translating sites acts invertibly by powers of $\alpha$, and the support on the whole interval has size at most $`e^{S_0}`$. Thus except with probability $O(q^2)$ the distance is at most $1/20$. Again use a quotient by a subspace, this time of dimension $`\lceil(S_0+10\ln N)/\ln2\rceil=o(b_0')`$. The same random space estimate gives a label within $N^{-4}$ of independent uniform in the joint law with the sum. Hence translating the sum by $\alpha^i$ and fixing the label costs at most $1/20+2N^{-4}$ in total variation. Pairing up to the lesser multiplicity in each pair of translated fibers gives an injection of at least $0.9$ of words with the required shift, using at most $`S_0+O(\ln N)`$ in log count of supports.

Take the product of this injection and the one in (9), keeping the other bits of the block unchanged. The matched fraction is at least $0.81$, the minimum number of changes is at least $b/3$, and the log count of supports is at most

~~~math
        (w+\eta)Nh^++o(\eta Ns)
          =\left(\frac{1-\Delta}{3}-29\eta+o(\eta)\right)Ns
          \le\lfloor\lambda b\rfloor\ln2.
~~~

Here we used $h^+/s=1+o(\eta)$ and $\lambda b\ln2=(1-\Delta)Ns/3$. Thus for any block with these sample sizes and uniform marginal samples in the two windows, the block passes at our fixed reduction except with probability $O(q^2+1/N)$.

## A partition attaining the probability bound

Choose three disjoint sets $`I_1,I_2,I_3`$ as in (9) in the complement of $`I_0`$, using successive groups of $\lfloor wN\rfloor$ sites there in increasing order. Each set consists of at most two intervals. Partition the $n$ sites into five columns given by these sets, $`I_0`$ off $i$, and the remainder. Their population fractions are

~~~math
       c_r=w+O(1/N)\ (r=1,2,3),\qquad
       c_0=\eta+O(1/N),\qquad c_4=\Delta+89\eta+O(1/N).
~~~

Use the first $l=\lceil K(1/2+\sqrt q)\rceil$ blocks as separate rows, and all remaining slots as one further row. Give the selected blocks types $1,2,3$ in numbers equal up to one. For

~~~math
                         z=\Delta/3+42\eta
~~~

prescribe fractions in a row of type $r$ by adding $z$ to $`c_r`$, subtracting $z/2$ from the other two main fractions, and leaving $`c_0,c_4`$ unchanged. Round counts to integers with errors at most one, preserving row totals. In particular the sample sizes for $`I_r`$ and $`I_0`$ are $(1/3+12\eta)b+O(1)$ and $\eta b+O(1)$ as needed above.

Fill the last row to give the correct column totals. Its fractions differ from the population fractions by $O(z/K+1/b)=O(q^2)$ in the three main columns, since the three types occur equally up to one and the last row has size comparable to $N$. In the two other columns the differences are $O(1/b)$. All counts are thus nonnegative.

For a row of size $`m_a`$ with prescribed fractions $`f_{aj}`$ the contribution to the negative log probability of this table is

~~~math
               m_a\sum_{j=0}^4 f_{aj}\ln(f_{aj}/c_j)
~~~

up to a total error $O(K\ln N)=o(Nq^2)$ over all rows. Indeed divide the product of the row multinomial coefficients by the full multinomial coefficient for the column counts and apply Stirling's estimate. In each selected row the sum without the factor $`m_a`$ is

~~~math
           \frac{z^2+2(z/2)^2}{2w}+o(q^2)
                      =\Delta^2/4+o(q^2).
~~~

This follows by Taylor expansion since all linear terms sum to zero, the three main fractions are bounded below, and rounding in the two small columns costs $O(1/(b^2\eta))$ after the linear terms. The corresponding sum in the last row is $O(q^4+1/(b^2\eta))=o(q^2)$. Since $lb/N=1/2+o(1)$, the probability of the prescribed counts is

~~~math
                           \exp(-N\Delta^2/8+o(Nq^2)).
~~~

Conditionally on these counts, each row has uniform marginal samples in each column. By the preceding construction the expected number of failures among the selected blocks is $O(l(q^2+1/N))=o(K\sqrt q)$. Markov gives at least half of all $K$ blocks passing with probability $1-o(1)$, at the same input. This proves the lower bound in (2).

## Averaging the first passing size

Each single size gives $`a_N\ge2^{-b}P_{N,b}`$. For an upper bound sum these quantities over $`b\le b_*`$ and add $`2^{-b_*}`$ for all later first passes and the default. By (2), for $0\le\Delta\le Cq$ we have

~~~math
      N^{-1}\ln(2^{-b}P_{N,b})
         =-q/3+q\Delta/3-\Delta^2/8+o(q^2).
~~~

The maximum of the quadratic is attained at $\Delta=4q/3$, giving $-q/3+2q^2/9$, and rounding $b$ to the nearest integer there costs $o(q^2)$. For $\Delta>Cq$ take $C$ sufficiently large in terms of the absolute constant in (6). That bound then gives a contribution at each size of at most $e^{-Nq/3}$. Since $\ln N=o(Nq^2)$ this proves (3).

The typical first passing size satisfies

~~~math
            \Pr\{(1-\eta)b_*\lt B_N\le(1+200\eta)b_*\}\longrightarrow1.
                                                                         \tag{10}
~~~

Indeed the proof of (6) extends to $\Delta\ge\eta$. The error in (5) is $o(\eta)$ since $\tau\ln(1/q)=o(\eta)$ and $`C_1`$ can be increased. The occupancy fractions then have error $o(\eta)$ by (1), and the log costs of the unions and conditioning are $o(N\eta^2)$ since $\lambda/\tau=q^{11/4}$. Sum this exponential bound over the early sizes. For the other side take $`b=\lfloor(1+200\eta)b_*\rfloor`$ and one window $I$ of fraction $1/3+24\eta+O(1/N)$ disjoint from $`I_0`$. With probability $1-o(1)$ a uniform block contains at least $\lceil(1/3+12\eta)b\rceil$ sites in $I$ and $\lceil\eta b/2\rceil$ sites in $`I_0`$ off $i$ by the hypergeometric variance bound. Subsample uniformly to these sizes. The proofs of (9) and the target pairing still apply with this new $w=1/3+24\eta$ and half as many target sites. Their total log count is at most $(1/3+25\eta+o(\eta))Ns$, within the allowed budget. Thus each block passes with probability $1-o(1)$ and Markov gives the claim. In particular the gain in (3) occurs at atypical sizes smaller than the window in (10).

## The binomial mean

Write $`q_N=s_N^{1/5}`$ and $`b_*(N)=Nq_N/(3\ln2)`$. Use

~~~math
        W_{j,N}=4^{-j}\binom{2j}{N-j}a_N,\qquad
        A_j=\sum_{N=j}^{2j}W_{j,N},\qquad
        G_j=\frac{\sum_{N=j}^{2j}(2j-N)W_{j,N}}{j A_j}.
~~~

**Corollary.** If uniform exponential growth fails, there is a set $\mathcal E$ of indices with $`|\mathcal E\cap[1,R]|\ll R^{3/4}\ln^2(2R)`$ such that uniformly for $`2^r\le j<2^{r+1}`$ as $r\to\infty$ outside $\mathcal E$,

~~~math
 \boxed{\begin{aligned}
         -\frac{\ln A_j}{j}&=\frac{2q_j}{3}-\frac{17q_j^2}{36}
                                     +o(q_j^2),
                  \\ G_j&\sim \frac{q_j}{6}
                        \gg\left(\frac{\ln\ln j}{\ln j}\right)^{3/5}.
 \end{aligned}}                                                         \tag{11}
~~~

Under the probability law giving $N$ mass $`W_{j,N}/A_j`$ and then weighting its permutations proportionally to $`2^{-B_N}`$, we have in the same ranges

~~~math
   \left(\frac{2j-N}{j q_j},\frac{1-B_N/b_*(N)}{q_N}\right)
                       \ \longrightarrow\ (1/6,4/3)
                           \quad\text{in probability}.                 \tag{12}
~~~

To prove these statements use the [dyadic drop estimate](a-sharp-threshold-for-many-disjoint-coset-matchings.md#pointwise-binomial-means-on-most-scales). Under failure $`s_N,h_N\to0`$ through all lengths. Set $`H_r=h_{2^{r+2}}`$. Outside the indicated exceptional set the logarithmic drop from $`h_{\lfloor2^r/(r+2)^6\rfloor}`$ to $`H_r`$ is at most $`r^{-3/4}=o(H_r^{6/25})`$, since $`H_r\gg(\ln r/r)^3`$. Both $`h_N`$ and $h^+$ lie between those endpoint values throughout $2^r\le N\le2^{r+2}$. The rate comparisons giving (4) imply

~~~math
                s_N=H_r(1+o(H_r^{6/25}))
~~~

uniformly there. In particular (1) holds throughout these ranges and $`q_N=q_j+o(q_j^2)`$. By (3) we may replace $`a_N`$ in the weights by $\exp(-vN)$ with

~~~math
                     v=q_j/3-2q_j^2/9
~~~

at a multiplicative cost between $`\exp(-o(jq_j^2))`$ and $`\exp(o(jq_j^2))`$.

With the replacement, the sum of the weights is

~~~math
        e^{-vj}\left(\frac{1+e^{-v}}2\right)^{2j}
                  \Pr\{\mathrm{Bin}(2j,p_0)\le j\},
            \qquad p_0=1/(1+e^v).
~~~

The probability is at least $1/2$. Thus the negative log divided by $j$ is $`2v-2\ln\cosh(v/2)+O(1/j)=2v-v^2/4+o(q_j^2)`$, giving the first line of (11). Under these replaced weights $N-j$ has the displayed restricted binomial law. For each fixed $\epsilon>0$ the probability of $`|(N-j)/j-2p_0|>\epsilon q_j`$ is at most $`4e^{-\epsilon^2 j q_j^2}`$, which remains $`o(q_j)`$ after restoring the original weights. Since $`1-2p_0\sim q_j/6`$, this proves the second line and the first coordinate of (12).

At every such $N$, the quadratic used to prove (3) loses at least $`\epsilon^2 q_N^2/8`$ outside $`|\Delta-4q_N/3|\le\epsilon q_N`$ in its range of use. The other ranges lose at least $`2q_N^2/9`$ before the $`o(q_N^2)`$ errors. Thus the conditional probability of the complement of this window, after weighting by $`2^{-B_N}`$, tends to zero uniformly. This gives the second coordinate of (12).

Finally, the equivalence between uniform growth and $`\limsup G_j>0`$ persists for this variable budget. Under growth the original fixed budget already gives $`a_N\le e^{-cN}`$ and the smaller allowed list can only decrease $`a_N`$. Under failure the [single-space construction](a-sharp-threshold-for-many-disjoint-coset-matchings.md#a-single-space-above-the-threshold) works at every large $N$ with our $\lambda$ and $b=\lceil(Ns+10\ln N)/(\lambda\ln2)\rceil\sim Nq/\ln2$. Indeed $Ns/b=o(1)$ and the weight and quotient error bounds there tend to zero. Its zero coset gives a passing adaptive list, so $`-\ln a_N=o(N)`$ at all lengths. The [finite inequalities (7)](a-fixed-radius-test-with-one-permutation-for-all-primes-of-a-given-length.md#a-linear-cutoff-and-a-finite-inequality-for-the-mean) use only $`2^{-N}\le a_N\le1`$ and give the equivalence. The lower bound in (11) still tends to zero. A positive absolute lower bound along a subsequence remains open.
