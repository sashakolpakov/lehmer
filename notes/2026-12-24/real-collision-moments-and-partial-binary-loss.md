# Real collision moments and partial binary loss

## All real powers

For a list of $n$ group elements let $A(I)$ denote the binary subset sums on positions $I$ and $C(I)$ the probability that two independent uniform subsets of $I$ give equal sums. For real $k\ge1$ and $z\ge0$ put

~~~math
                 G(z,k)=\sum_{I\subseteq[0,n)} z^{|I|} C(I)^k .
~~~

**Theorem.** Under the same hypotheses as the [integer moment bound (1)](a-relative-error-for-growing-collision-moments-on-one-set.md#a-generating-function-at-a-growing-power), with $H$ in place of $h$, for each fixed $`0<\epsilon<1`$ and all sufficiently small $H$ and sufficiently large real $k$, uniformly for $\ln(1+z)\le(1-\epsilon)kH$,

~~~math
 \boxed{\displaystyle
       n\ln(1+z2^{-k})\le\ln G(z,k)
             \le n z 2^{-k}\big(1+O_\epsilon(e^{-c_\epsilon k})\big).} \tag{1}
~~~

In particular one may take any list of distinct powers of a nontorsion unit with log measure $H$, or a prime reduction preserving all binary equalities. The lower bound uses $`C(I)\ge 2^{-|I|}`$. Interpolating logarithms between integer powers loses a constant factor on the right. To locate the cost of losing a small fraction of the bits to within $o(1)$ per lost bit, we retain the displayed relative error.

### Removing the fractional part on small products

Set $m=\lfloor k\rfloor$ and $u=k-m$. Use the character space of the [one-character estimates (2)](a-relative-error-for-growing-collision-moments-on-one-set.md#two-estimates-for-one-character) with Haar law $\mu$, writing $`c_i`$ for the real part of the character at site $i$ and $`w_i=(1+c_i)/2`$. Take $m$ independent characters and set $`Y_i=\prod_{j=1}^m w_i(\chi_j)`$. By Fourier inversion $G(z,k)$ is the expectation of

~~~math
           Q=\sum_I C(I)^u\prod_{i\in I} z Y_i .
~~~

Fix the parameter $a$ from the [joint law estimate (5)](a-relative-error-for-growing-collision-moments-on-one-set.md#several-characters-with-a-common-law) sufficiently small in terms of $\epsilon$. Use the same cutoff $\delta=(1-\xi)^{am}=e^{-c m}$ as in its proof. At fixed characters split the positions into $`B=\{i:Y_i\ge\delta\}`$ and its complement $V$.

By $`0\le w_i\le1`$, $C(I)\le C(I\cap V)$. Sum freely over the choices in $B$. In $V$ put $`p_i=z2^{-u}Y_i/(1+z2^{-u}Y_i)`$ and take an independent sample $J$ with these inclusion probabilities. Thus

~~~math
 Q\le \prod_{i\in B}(1+zY_i)
            \prod_{i\in V}(1+z2^{-u}Y_i)
            \,\mathbb E_J\left[(2^{|J|} C(J))^u\right].
~~~

By concavity the last factor is at most the $u$-th power of

~~~math
  \mathbb E_J\,2^{|J|} C(J)
       =\mathbb E_\mu\prod_{i\in V}(1+p_i c_i)
       \le\mathbb E_\mu\exp\left(\sum_{i\in V} p_i c_i\right).
~~~

The log of this last integral is at most $`C(p_*/H)\sum_{i\in V}p_i`$, where $`p_*=\max_{i\in V}p_i`$ with zero for the empty set. Indeed use the quadratic estimate at $`p_*`$ and convexity of the log integral, averaging masks with weights $`p_i/p_*`$. The case $`p_*=0`$ is immediate. We have $`p_*/H\le z\delta/H\le k e^{kH}\delta\le e^{-c' m}`$ for large $m$ and small $H$. Hence

~~~math
       \ln Q\le
          \ln(1+z)|B|+
          z\,2^{-u}(1+O(e^{-c'm}))\sum_i\min(\delta,Y_i).              \tag{2}
~~~

### Charging the entropy once

Use the joint law with density $Q/G(z,k)$ relative to $\mu^m$, and let $K$ be its relative entropy. The [large-product bound (6)](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-large-product) and the [small-product estimate](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-small-product) apply to this law. Indeed $\ln(1+z)\le(1-\epsilon/2)mH$ eventually. They give

~~~math
 \begin{aligned}
   \mathbb E|B|&\le n e^{-3m}+
                        \frac{1+2a}{1-2a}\frac{K}{mH},
   \\ \mathbb E\sum_i\min(\delta,Y_i)&\le
      n 2^{-m}(1+O_a(e^{-c_a m}))+\frac{aK}{(1+z)mH}.
 \end{aligned}
~~~

Since $z/(1+z)\le\ln(1+z)$, the total coefficient of $K$ from (2) is at most $`(1-\epsilon/2)((1+2a)/(1-2a)+2a)<1`$ for $a$ small enough. Substitute into $\ln G=\mathbb E\ln Q-K$. This proves (1).

## The cost of a partial loss of bits

Suppose the first $n$ powers of an element, starting at one, have exactly the same binary equalities as the first $n$ powers of a nontorsion algebraic unit of degree $f$ and log measure $H\to0$. Write

~~~math
     D=\frac{\ln |A([0,n))|}{n\ln2},\qquad
     \rho=b/n,\qquad \Lambda=\ln(D/\rho),\qquad
     v=j/b,\qquad F(v)=v+(1-v)\ln(1-v).
~~~

Use $D\ln2\sim H$, $\Lambda\to\infty$ and $D\Lambda\to0$. For a uniform $b$-set with law $U$ take any loss $R(I)$ in bits satisfying

~~~math
     b-\log_2|A(I)|\le R(I)\le b+\log_2 C(I).
~~~

For instance the log of the size can be replaced by the Shannon entropy in bits. Take positive integers $j$ with

~~~math
    0\lt v\le1-\eta,\qquad
    \ln(1/v)=o(\Lambda),\qquad
    f\ln(4n)=o(j/\Lambda)                                             \tag{3}
~~~

for any fixed $\eta>0$. Put $`P_j=U\{R(I)\ge j\}`$ and let $`B_j`$ be the infimum of $`D_{\rm KL}(V\Vert U)`$ over laws on the $b$-sets with $`\mathbb E_V R(I)\ge j`$.

**Theorem.** The two costs have the same expansion,

~~~math
 \boxed{\begin{aligned}
      -\ln P_j &= j(\Lambda+\ln\Lambda)+b F(v)+o(j),
           \\ B_j &= j(\Lambda+\ln\Lambda)+b F(v)+o(j).
 \end{aligned}}                                                       \tag{4}
~~~

For $v\to0$ the cost per bit is $\Lambda+\ln\Lambda+o(1)$ even when $v$ tends to zero faster than every inverse power of $\Lambda$. The range in (3) concerns a partial loss, complementing the [transition near total loss](the-number-of-small-binary-sumsets-below-the-growth-scale.md#the-change-at-one).

### Lower bound on both costs

Let $`0<\epsilon<1/4`$ be fixed. Choose a real $w>1$ by

~~~math
    z=(1-\epsilon)wH/\ln2,\qquad
    n z e^{-w}=b-j .
~~~

The decreasing branch of $w e^{-w}$ gives a unique such choice eventually. Since $D\ln2\sim H$ and $v\le1-\eta$,

~~~math
    w=\Lambda+\ln\Lambda-\ln(1-v)+\ln(1-\epsilon)+o(1).
~~~

Use $k=w/\ln2$ in (1). In particular $\ln(1+z)\le(1-\epsilon)kH$. Because $\ln(1/v)=o(\Lambda)$, the relative error in (1) costs $o(j)$ here. Keeping just the term at size $b$ yields

~~~math
 \begin{aligned}
    \ln\mathbb E_U e^{w R(I)}
         &\le wb-b\ln z-\ln\binom nb+\ln G(z,k)
         \\ &\le -b\ln(1-v)-j+o(j).
 \end{aligned}
~~~

Indeed $\ln\binom nb=b\ln(n/b)+b+O(b^2/n+\ln(2b))$ with error $o(j)$ by (3) and $\rho=D e^{-\Lambda}$. For any law in the infimum, comparison with the law proportional to $e^{wR}U$ gives

~~~math
      B_j\ge wj+b\ln(1-v)+j-o(j)
       =j(\Lambda+\ln\Lambda+\ln(1-\epsilon))+b F(v)-o(j).
~~~

Conditioning on the event gives $`B_j\le-\ln P_j`$. Let $\epsilon\downarrow0$.

### Upper bound by filling a segment

Use

~~~math
   m=\left\lfloor\frac{j\ln2}{H\Lambda}\right\rfloor,\qquad
   l=j+\left\lceil\frac{mH+f\ln(4n)}{\ln2}\right\rceil .
~~~

The [embedding box bound](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) shows that the first $m$ sites have at most $2^{l-j}$ sums. If $I$ contains exactly $l$ of them, its remaining $b-l$ sites can increase the log count by at most $b-l$ bits. Thus $R(I)\ge j$.

Here $l/j=1+1/\Lambda+o(1/\Lambda)$, $l/m=o(1)$, $m/n=o(1)$ and $m\rho=o(j)$. We have $l\le b$ eventually. In falling factorial notation the probability of exactly $l$ hits is

~~~math
       \binom ml\frac{(b)_l}{(n)_l}
            \prod_{i=0}^{m-l-1}\left(1-\frac{b-l}{n-l-i}\right).
~~~

The log of the last product is $O(m\rho)=o(j)$. Stirling's formula gives $\ln\binom ml=l\ln(m/l)+l+o(j)$ and

~~~math
        \ln\frac{(b)_l}{(n)_l}
             =l\ln\rho-bF(l/b)+o(j).
~~~

Since $l/b$ stays bounded away from one, $b F(l/b)=b F(v)+o(j)$. Also $\ln(l/(m\rho))=\Lambda+\ln\Lambda+o(1)$. Therefore

~~~math
       -\ln P_j\le l\left(\ln\frac{l}{m\rho}-1\right)+bF(v)+o(j)
             = j(\Lambda+\ln\Lambda)+bF(v)+o(j).
~~~

This proves (4).

## A finite test for uniform growth

Use the [retained integer strides and common size](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride) at an $n$-bit minimum with original rate $s$. Set $W=\ln(1/s)/2$, $T=\sqrt W\ln W$, $b=\lfloor n\sqrt{s}\exp(-T)\rfloor$ and use $D$ and $\Lambda$ at the chosen stride. If uniform growth fails then on the stated bands we have $3T/4-O(1)\le\Lambda\le T+O(1)$, $H\sim D\ln2$ and $f\ln(4n)\ll ns^{13/12}$ by the [lift estimates (3)](the-entropy-cost-of-forcing-many-deletions-at-one-stride.md#lower-bound-for-every-law-on-samples). In particular (3) holds throughout $\ln(b/j)=o(T)$, $j\le(1-\eta)b$. The [largest-fiber estimate](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md) shows that the same probability formula holds for the log in bits of the largest multiplicity.

Take for example $j=\lceil b\exp(-\sqrt T)\rceil$. On a set of positive dyadic indices $l$ with divergent sum of reciprocals, take $n=2^l$. It would suffice to prove that for some fixed $\epsilon>0$ and sufficiently small $`s_0>0`$, at all sufficiently large such indices either $`s\ge s_0`$ or one minimizing pair and one retained stride with $\Lambda>1$ satisfy

~~~math
       \Pr_U\{|A(I)|\le 2^{b-j}\}
             \ge\left(\frac{1+\epsilon}{\Lambda e^\Lambda}\right)^j. \tag{5}
~~~

Indeed $bF(v)=o(j)$ here. Under failure (4) excludes (5) on all sufficiently large indices except a set with finite reciprocal sum, and $s\to0$ there. Under uniform growth take $`s_0`$ below the uniform lower bound. The fixed gain in the $j$-th root is still missing. This sample requires a gain on a smaller scale than the [test at the full sample size](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle).

The minimum number of deletions to obtain distinct binary sums can be larger than all these losses. Its [two bounds](the-entropy-cost-of-forcing-many-deletions-at-one-stride.md#a-finite-test-on-the-count-of-samples) still differ in the logarithmic term.
