# Two equally rare binary counts at different strides

## A conditional probability in one prime cycle

For an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$, write

~~~math
    S_r(I)=\ln\left|\sum_{i\in I}\{0,x^{ri}\}\right|,\qquad
    s=S_1([0,n))/n.
~~~

Minimize $s$ over these inputs and use any winner. The test here uses **the same positions** at two multipliers $x$ and $x^q$. Put

~~~math
   b=\lfloor n s^{25/24}\rfloor,\quad L=\ln(ns/b),\qquad
   e^{\sqrt L}\le q\le 2e^{\sqrt L},\quad q\ \text{prime},\qquad
   R=\ln q,\quad L_q=L+R .
~~~

We use these parameters when $b\ge1$ and $L$ is large. For a uniform $b$-set $I\subset[0,n)$ consider

~~~math
   E_1=\left\{S_1(I)\le \frac{b\ln2}{L}\right\},\qquad
   E_q=\left\{S_q(I)\le
               \frac{b\ln2}{L_q}\big(1+R+\ln(L_q/L)\big)\right\}.
~~~

**Theorem.** Suppose uniform exponential growth fails. Omit dyadic bands whose indices have finite reciprocal sum. For every sufficiently large width $n$ in the remaining bands, uniformly over the minimizers and the primes $q$ above,

~~~math
 \boxed{\begin{aligned}
    b^{-1}\ln\Pr(E_i)&=-L-\ln L+\ln(\ln2)+o(1)
                                  &&(i=1,q),
    \\ b^{-1}\ln\Pr(E_q\mid E_1)&=-(1+o(1))\sqrt L .
 \end{aligned}}                                                      \tag{1}
~~~

The same conditional exponent holds in reverse. Both marginal probabilities agree to a factor $\exp(o(b))$. In the proof the two thresholds allow very different numbers of freely chosen positions.

Thus a sufficient estimate for uniform growth uses just the fraction of good first sets that also pass the second test. For some fixed $`0<c<1`$ and sufficiently small $`s_0>0`$, at $n=2^j$ on a set of indices of divergent reciprocal sum, prove that either $`s\ge s_0`$ or some minimizer and some such prime $q$ have $`\Pr(E_1)>0`$ and

~~~math
                   \boxed{\Pr(E_q\mid E_1)\ge e^{-c b\sqrt L}.}        \tag{2}
~~~

Indeed under failure $s\to0$ and (1) contradicts (2) on every sufficiently large retained index. In the other direction uniform growth gives the first alternative. The overlap required by (2) remains open.

The same proof gives (1) with $\sqrt L$ on the right replaced by $R$ for **every** prime stride with $R\to\infty$ and $R\ln L=o(L)$. For a fixed odd prime the [exact conditional exponent](#the-exact-penalty-at-a-fixed-prime) is different.

## A mixed generating function

Take two lists of powers at the same $n$ positions, each with the binary equality partition of distinct powers of a nontorsion algebraic unit. The units may be different. Their log Mahler measures are $`H_1,H_2`$ and $`C_i(I)`$ is the probability that two independent fair words on $I$ give the same sum in list $i$. Different pairs of words are independent. Let $`k=k_1+k_2\to\infty`$ with nonnegative integer counts $`k_i`$ and assume $`H_i\to0`$,

~~~math
    |\ln(H_1/H_2)|=o(k),\qquad D=k_1 H_1+k_2 H_2 .
~~~

Suppose each nonzero $`k_i`$ is at least $\gamma k$ for some fixed $\gamma>0$. Then for fixed $`0<\epsilon<1`$ and $0\le\ln(1+z)\le(1-\epsilon)D$,

~~~math
 \boxed{\displaystyle
      \ln\sum_{I\subseteq[0,n)} z^{|I|}
                      C_1(I)^{k_1} C_2(I)^{k_2}
           \le n z\,2^{-k}(1+O_{\gamma,\epsilon}(e^{-c_{\gamma,\epsilon} k})).} \tag{3}
~~~

Here $`c_{\gamma,\epsilon}>0`$. It is important that the cutoff uses the **sum** of the two costs, even when their ratio diverges.

We adapt the [single-list estimate (5)](a-relative-error-for-growing-collision-moments-on-one-set.md#several-characters-with-a-common-law). Work on the product of the two character tori, with $`k_i`$ independent Haar characters of type $i$ in the reference law. In a joint law of finite relative entropy $K$ against this reference, expose the characters in any fixed order. For column $j$ let $`h_j`$ be its log measure and $`K_j`$ the relative entropy of its conditional law against its reference measure. The chain rule gives $`\sum_j\mathbb E K_j=K`$. For site $v$ put

~~~math
       w_{v,j}=(1+\Re\chi_j(y_{v,j}))/2,\qquad
       Y_{v,j}=\prod_{l\le j}w_{v,l},\qquad Y_v=Y_{v,k},
~~~

where $`y_{v,j}`$ is the power in the type of column $j$.

Fix small $a>0$. Repeat the [success estimate (4)](a-relative-error-for-growing-collision-moments-on-one-set.md#two-estimates-for-one-character) for $`w_{v,j}\ge1-\xi`$, taking $\xi$ sufficiently small. In detail choose $\lambda>0$ with $2\lambda^{a\gamma}\le e^{-3}$. For sites where the conditional probability of success exceeds $\lambda$, the sum of those conditional probabilities is at most $`(1+2a)K_j/h_j`$ by absorption of the site term in (4) there. At a fixed site the probability of at least $a\gamma k$ successes with conditional probability at most $\lambda$ is bounded by $2^k\lambda^{a\gamma k}$ by successive conditioning.

Set $\delta=(1-\xi)^{a\gamma k}$. If $`Y_v\ge\delta`$, then at most $a\gamma k$ columns fail. Each column weight $`h_j`$ is at most $D/(\gamma k)$. Thus except on the preceding exceptional event the total weight of successes with conditional probability exceeding $\lambda$ at that site is at least $(1-2a)D$. Multiplying the absorption bound by the column weights and summing proves

~~~math
     \mathbb E\#\{v:Y_v\ge\delta\}
        \le ne^{-3k} + \frac{1+2a}{1-2a}\frac K D .                  \tag{4}
~~~

For small products use the [capped recursion](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-small-product) with

~~~math
   B=1+z,\quad t=B\delta D/a,\quad
   u_j=1/2+C t/(2h_j),\qquad
   V_j(y)=\min\left(\delta,y\prod_{l>j}u_l\right).
~~~

Indeed $D=o(k)$ and $`D/h_j\le k\exp(o(k))`$, so $`t/h_j`$ is exponentially small in $k$ uniformly. When $`u_j v<\delta`$ for $`v=Y_{i,j-1}\prod_{l>j}u_l`$, the weight $v/(2\delta)$ is at most one. Use these weights on the uncapped sites and zero elsewhere in the conditional cosine bound (3) of the linked note. This bounds the expected increase of $`\sum_i V_j(Y_{i,j})`$ from the preceding step by $`\delta K_j/t`$ conditional on the past. Iteration yields

~~~math
        \mathbb E\sum_i\min(\delta,Y_i)
              \le n2^{-k}(1+O(e^{-c'k}))+\frac{aK}{BD}.
~~~

Use $`\ln(1+zY_i)\le z\min(\delta,Y_i)+\ln(1+z)\mathbf1_{\{Y_i\ge\delta\}}`$ and $z/B\le\ln(1+z)$. By Fourier inversion the generating function in (3) is the expectation of $`\prod_i(1+zY_i)`$ under the reference law. Tilt by this product. The log generating function is $`\mathbb E\sum_i\ln(1+zY_i)-K`$ under the tilt. Taking $a$ small enough that $(1-\epsilon)(a+(1+2a)/(1-2a))\le1$ proves (3).

## Applying the estimate at two strides

Use the [band and field estimates (6)–(7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-lower-bound-on-the-number-deleted). The original input lifts to a nontorsion unit $\alpha$ of degree $f$ and log measure $H\sim s$. Also $s\to0$ and

~~~math
             f\ln(4n)\ll n s^{13/12}/\ln(1/s)=o(b/L).
~~~

In particular $b\sim n s^{25/24}$ and $L\sim\ln(1/s)/24$ since $f\ge1$. For an odd prime $q$ the field index at $\alpha^q$ divides $\gcd(q,2(q-1))=1$, so its log measure is $qH$. As $R=o(L)$, $qHL\to0$. Both lists of powers reduce with their full binary equality partitions, since the log norm of a nonzero binary difference on the powered list is at most $`nqH+f\ln n=o(n)<\ln p`$, and likewise at the original input. In particular the box bounds for any prefix of length $m\le n$ are

~~~math
               S_1([0,m))\le mH+f\ln(4n),\qquad
               S_q([0,m))\le mqH+f\ln(4n).                           \tag{5}
~~~

For this application index the two types by $1,q$. If the respective support caps are $`d_1,d_q`$, (3) and $`C_i(I)\ge e^{-S_i(I)}`$ show that the joint event has log probability divided by $b$ at most

~~~math
    \frac{k_1 d_1+k_q d_q}{b} -1-\ln(nz/b)+o(1)                       \tag{6}
~~~

when $nz2^{-k}=o(b)$. We used $b/n\to0$ and Stirling's formula. When one $`k_i`$ vanishes the same estimate holds for the other event alone.

### Matching the individual exponents

For $i=1,q$ use $`R_i=\ln i`$, $`L_i=L+R_i`$, $`u_i=R_i+\ln(L_i/L)`$, so $`d_i=b\ln2(1+u_i)/L_i`$. In the single-event estimate take

~~~math
       k_i=\left\lceil\frac{L_i+3\ln L_i}{\ln2}\right\rceil,\qquad
       z=(1-\epsilon)k_i i H .
~~~

Then $`nz2^{-k_i}/b\ll L_i^{-2}`$ and $`k_i d_i/b=1+u_i+o(1)`$ since $R\ln L=o(L)$. The right side of (6) is

~~~math
       -L-\ln L+\ln(\ln2)-\ln(1-\epsilon)+o(1).
~~~

Let $\epsilon\downarrow0$ after the list limit.

For a matching lower bound use

~~~math
       l_i=\lfloor b u_i/L_i\rfloor,\qquad
       m_i=\left\lfloor\frac{b\ln2/L_i-f\ln(4n)}{iH}\right\rfloor .
~~~

Choose $`b-l_i`$ positions in the first $`m_i`$ and $`l_i`$ anywhere outside. This meets the cap by (5). Here $`m_i/b\to\infty`$ and $`m_i/n\sim(\ln2)e^{-L_i}/L_i`$. For any such segment size $m$ and $l=o(b)$, Stirling gives

~~~math
       b^{-1}\ln\frac{\binom m{b-l}\binom{n-m}l}{\binom nb}
              =\ln(m/n)+(l/b)\ln((n-m)/m)+o(1).                     \tag{7}
~~~

With $`l_i,m_i`$ the second term is $`u_i+o(1)`$, again by $R\ln L=o(L)$. This proves the marginal estimates, including for fixed odd primes.

### A growing prime

Take $R\to\infty$, $R\ln L=o(L)$ and fix any $`0<\gamma<1/2`$. Put

~~~math
     k=\left\lceil\frac{L_q+3\ln L_q}{\ln2}\right\rceil,\qquad
     k_q=\lceil\gamma k\rceil,\qquad k_1=k-k_q,\qquad
     z=\tfrac12(k_1+q k_q)H .
~~~

Equation (3) applies since $R=o(k)$, and $nz2^{-k}=o(b)$. Now $`\ln(nz/b)=L_q+\ln L+O_\gamma(1)`$ and $`(k_1d_1+k_qd_q)/b=1+\gamma R+o(1)`$. Consequently, after subtracting the marginal exponent in (6),

~~~math
             b^{-1}\ln\Pr(E_q\mid E_1)
                          \le -(1-\gamma)R+O_\gamma(1).
~~~

Let $\gamma\downarrow0$ after dividing by $R$ and taking the upper limit. Conversely choose all positions in the first $`m_q`$ sites defined above. They also meet the first cap by (5), since $`m_q H\le b\ln2/(qL_q)`$. Using (7) with $l=0$ gives $`b^{-1}\ln\Pr(E_q\mid E_1)\ge -R-\ln(L_q/L)+o(1)`$. This proves (1) and its stated extension.

## The exact penalty at a fixed prime

For any fixed odd prime $q$, use the same definitions of both events. Put $v=\ln q/(q-1)\in(1/q,1)$. Then

~~~math
      \boxed{\displaystyle
              b^{-1}\ln\Pr(E_q\mid E_1)=1-v+\ln v+o(1).}            \tag{8}
~~~

The constant is negative. Its magnitude grows without bound as the fixed prime increases.

Indeed take $k$ as in the growing-prime proof and use $\gamma=(1/v-1)/(q-1)\in(0,1)$ with $`k_q=\lceil\gamma k\rceil`$ and $`z=(1-\epsilon)(k_1+qk_q)H`$. We have $1+\gamma(q-1)=1/v$ and $\gamma\ln q=1-v$. Formula (6) gives the upper bound in (8) upon subtracting the marginal exponent and letting $\epsilon\downarrow0$. For a lower bound take $l=\lfloor(1-v)b/L\rfloor$ outside positions and a segment of length

~~~math
    m=\left\lfloor
       \min_{i\in\{1,q\}}\frac{d_i-l\ln2-f\ln(4n)}{iH}
                  \right\rfloor
           \sim\frac{v b\ln2}{HL}.
~~~

Both choices in the minimum have this asymptotic since $v+\ln q=qv$. The two caps hold by (5). The count in (7) gives exactly (8).

Equivalently, for any prescribed fixed $A>0$, choose a single odd prime with $v-1-\ln v>A$. It suffices in (2) to use that prime at every width and the lower bound $e^{-Ab}$. The matched marginal probabilities alone do not prove such an overlap.

## The same penalty using one sumset and its iterated sum

The two different rates can also come entirely from the alphabets. At the original multiplier on the same sample put $`A=\sum_{i\in I}\{0,x^i\}`$ and write $j A$ for the sum of $j$ copies. Fix an integer $M>2$, put $u=\ln M/\ln2$ and $v=\ln u/(u-1)$, and take

~~~math
  F_2=\{\ln|A|\le (1+\ln u)b\ln2/L\},\qquad
  F_M=\{\ln|(M-1) A|\le b\ln M/L\}.
~~~

On the same bands under failure,

~~~math
 \boxed{\begin{aligned}
    b^{-1}\ln\Pr(F_i)&=-L-\ln L+\ln(\ln M)+o(1)
                              &&(i=2,M),
    \\ b^{-1}\ln\Pr(F_M\mid F_2)&=1-v+\ln v+o(1).
 \end{aligned}}                                                      \tag{9}
~~~

Thus for every $`A_0>0`$ a sufficiently large **fixed** $M$ makes the conditional probability at most $`e^{-A_0 b}`$. In particular, among the sets with small binary count, all but this fraction have

~~~math
                    |(M-1) A|>|A|^{u/(1+\ln u)}.
~~~

For the proof, the alphabet with $j$ digits $0,\ldots,j-1$ gives exactly the support $(j-1)A$. Norm preservation and the box upper bound in (5) apply for both fixed alphabet sizes with $H$ as rate and $f\ln(4Mn)$ as error. Indeed the norm estimate uses $nH+f\ln(Mn)=o(n)$, and the coordinate bounds in the embedding boxes increase by at most $M$.

In (3) use the collision probabilities of uniform words in the respective alphabets. Replace $2^{-k}$ by $`2^{-k_2}M^{-k_M}`$, and use $`D=(k_2+k_M)H`$. To verify this change, the Fourier factor at alphabet size $j$ is

~~~math
        \left|j^{-1}\sum_{a=0}^{j-1}e^{ia\theta}\right|^2
          = j^{-1}+\sum_{l=1}^{j-1}\frac{2(j-l)}{j^2}\cos(l\theta).
~~~

It lies in $[0,1]$ and reaches one only at phase zero modulo $2\pi$. Thus the same conditional success bound follows by decreasing $\xi$, and the exceptional probability in (4) can be made at most $e^{-(1+\ln M)k}$ by decreasing $\lambda$. In the small-product recursion use $`u_j=1/j+C t/H`$ for a column of alphabet size $j$ and $t=M B\delta D/a$. Indeed the uncapped weights are at most $M\delta$, and each harmonic obeys the same conditional cosine bound since its Haar law is unchanged. Multiply these bounds by the nonnegative cosine coefficients, whose sum is at most one. The entropy cost per step is at most $`M\delta K_j/t`$, and the product of the factors is $`2^{-k_2}M^{-k_M}(1+O(e^{-c k}))`$. All constants may depend on the fixed alphabet size.

Write $P=L+3\ln L$. In (6) take

~~~math
     k_2=\lceil(1-\theta)P/\ln2\rceil,\qquad
     k_M=\lceil\theta P/\ln M\rceil,\qquad
     z=(1-\epsilon)(k_2+k_M)H.
~~~

Here $0\le\theta\le1$ is fixed and $`n z 2^{-k_2}M^{-k_M}=o(b)`$. Relative to $-L-\ln L+\ln(\ln M)$ the resulting upper exponent after letting $\epsilon\downarrow0$ is

~~~math
      (1-\theta)\ln u-\ln(1-\theta+\theta/u)-\ln u.
~~~

Either endpoint gives zero for its marginal. The choice $1-\theta=(1/v-1)/(u-1)$ gives $1-v+\ln v$ for the joint event.

For the lower bounds use (7). At $`F_2`$ take $\lfloor b\ln u/L\rfloor$ outside positions and a segment of length asymptotic to $b\ln2/(HL)$. At $`F_M`$ take none outside and length asymptotic to $b\ln M/(HL)$. For the intersection use $\lfloor(1-v)b/L\rfloor$ outside positions and length asymptotic to $v b\ln M/(HL)$. In each case take the actual length to be the floor of the minimum over the required alphabets $j$ of their log budget minus $l\ln j+f\ln(4Mn)$, divided by $H$. These lengths follow from $v+\ln u=uv$. This proves (9). A lower bound exceeding the conditional exponent in (9) with positive fixed slack would also establish uniform growth.
