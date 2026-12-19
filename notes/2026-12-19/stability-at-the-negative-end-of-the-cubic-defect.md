# Stability at the negative end of the cubic defect

The [signed cubic estimate](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-test-on-the-counts) has a rigid extreme case. Up to a small part of the expanding log measure, the expanding roots have to form a regular polygon, with **one root per vertex**. The error in angle is small even relative to the radial distance from the unit circle.

The [earlier near-equality estimate](../2026-12-18/the-sparse-pressure-at-maximal-projection-fourth-moment.md#the-distribution-forced-by-near-equality) determines the distribution of coefficient magnitudes. To recover their locations and signs, the combinatorial step uses differences of a set of indices where a correlation is almost as large as the norm of the remaining tail. These differences must nearly fill the same set.

## Statement

Take a finite Blaschke product $B$ with real coefficients, positive constant term $\gamma=e^{-H}$ and $H>0$. Write

~~~math
    B(z)=\gamma\left(1+\sum_{j\ge1}c_j z^j\right),\qquad
    A=\sum_{j\ge1}c_j^2=e^{2H}-1,\qquad
    \delta=1-\frac{(2+A)\sum_{j\ge1}c_j^4}{A^3}.
~~~

Thus $0\le\delta\le1$ by [the fourth moment bound](the-cubic-correction-to-the-transition-bias.md#preliminary-identities). Use the norm of square summable Taylor coefficients. For a positive integer $q$ and $`\sigma\in\{1,-1\}`$ set

~~~math
          R_{q,\sigma}(z)=\frac{\gamma-\sigma z^q}{1-\sigma\gamma z^q},
          \qquad \mathcal Z_{q,\sigma}=\{w:w^q=\sigma\gamma\}.
~~~

For points in the open disk write $\rho(w,u)=|w-u|/|1-\bar w u|$. For a matching of distinct model vertices $w$ to distinct zeros $u$ of $B$, counting multiplicities, use the cost

~~~math
          \mathcal C=\frac1q
              \left(\#\{\text{unmatched vertices}\}
                   +\sum_{\text{matched }(w,u)}\rho(w,u)\right).
~~~

**Theorem.** As $H\to0$ the following are equivalent.

1. $\delta\to0$.
2. For some $q,\sigma$ one has $`\|B-R_{q,\sigma}\|_2^2=o(H)`$.
3. For some $q,\sigma$ there is a matching with $\mathcal C=o(1)$.

In fact if $\delta+H$ is sufficiently small we can achieve

~~~math
      \boxed{\displaystyle
           H^{-1}\|B-R_{q,\sigma}\|_2^2\ll(\delta+H)^{1/8},\qquad
           \mathcal C\ll(\delta+H)^{1/16}.}                         \tag{1}
~~~

For sufficiently small $H$, conversely $\delta\ll\sqrt{\mathcal C}$ for any matching and choice of $q,\sigma$. All constants are absolute.

For a reciprocal unit let the zeros be the inverses of its expanding conjugates. At a match with $\rho(w,u)=o(1)$, the expanding conjugate lies within $o(H/q)$ of $1/w$. This follows from $|w-u|\le \rho(w,u)(1-|w|^2)/(1-\rho(w,u))$. Such pairs cover $1-o(1)$ of the vertices and account for $1-o(1)$ of $H$, since each contributes $(1+o(1))H/q$ and the log contributions are nonnegative.

For the [ordinary return clock with cost at most H plus its fourth power](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-test-on-the-counts), let $e=1-C_1$ for the affinity of a unit translation. Its expansion gives

~~~math
           \frac{C_2-C_1^4}{e^3}=-1+\delta+o(1).
~~~

Thus this theorem characterizes the endpoint $-1$ with only two translations. A high root substitution can give it even when the contribution of each expanding conjugate tends to zero.

## An almost extremal set of differences

For $j\ge1$ put $s_j=-c_j/A$, $p_j=A s_j^2$ and $r_i=\sum_{j>i}p_j$ for $i\ge0$. Then $r_0=1$. The vectors $`F_i=(\sqrt A\,s_{i+j})_{j\ge1}`$ satisfy

~~~math
        \|F_i\|^2=r_i,\qquad \langle F_i,F_0\rangle=s_i
                                      \quad(i\ge1).
~~~

The second identity follows by comparing Fourier coefficients of $|B|^2=1$ on the boundary. It gives

~~~math
 \begin{gathered}
     d_i=\|F_i-s_i F_0\|^2=r_i-s_i^2\ge0,\qquad
     \sum_{i\ge1}p_i d_i=\delta/2,
              \\ |s_j-s_i s_{j-i}|\le\sqrt{d_i}\qquad(1\le i\lt j).        \tag{2}
 \end{gathered}
~~~

For the sum use $\sum_i p_i r_i=(1-\sum_i p_i^2)/2$. For the inequality shift $F_i-s_i F_0$ to the left by $j-i$ sites and take the inner product with $F_0$.

Set $z=(\delta+A)^{1/8}$ and $T=\ln(1/z)$. We take $z$ sufficiently small. Call $i$ good if $d_i\le z^4$, and put

~~~math
                       E=\{i\ge1:r_i\ge z,\ i\text{ good}\}.
~~~

The total $p_i$ at bad sites is at most $z^4/2$. Also $r_{i-1}=r_i+A s_i^2\le(1+A)r_i$, so no $r_i$ vanishes. At a good site with $r_i\ge z/2$,

~~~math
       \ln(r_{i-1}/r_i)=\ln(1+A)-O(A z^3).
~~~

For the bad sites with $r_i\ge z/2$ these logarithms have total at most $2\sum_{\rm bad}p_i/z\le z^3$. Therefore, uniformly for $z/2\le x\le1$,

~~~math
   2H\,\#\{i\text{ good}:r_i\ge x\}
         =\ln(1/x)+O(A+z^3(1+T)).                                   \tag{3}
~~~

Indeed telescope until the last $r_i\ge x$. The crossing step costs at most $\ln(1+A)=2H$ and the good steps have size at least $H$.

Write $m=|E|$, so $2Hm=T+O(z^2)$. For $i<j$ in $E$, (2) and $|s_i|\le1$ give

~~~math
          |s_{j-i}|\ge\sqrt{z-z^4}-z^2,\qquad
                              s_{j-i}^2\ge z-4z^2.
~~~

All positive differences thus have $r_{j-i}\ge z-4z^2$. The bad differences number at most $z^4/(2A(z-4z^2))$ since each carries $p$-mass at least $A(z-4z^2)$. By (3), for $D_+=(E-E)\cap\mathbb Z_{>0}$,

~~~math
             |D_+\setminus E|\ll z/H,\qquad
             |E\setminus D_+|\ll z/H                                \tag{4}
~~~

where the second bound uses $|D_+|\ge m-1$.

## The progression and its signs

Let $q=\gcd(E-E)$ be the positive greatest common divisor of the differences. Translate $E$ to start at zero and divide by $q$, obtaining $E'$ with maximum $L$. Its image $Y$ modulo $L$ has size $m-1$. In passing from $E'-E'$ to $Y-Y$ we lose at least $m$ elements. Each interior element $u$ of $E'$ occurs together with $u-L$, and $-L,0,L$ represent zero. Thus

~~~math
                |Y-Y|\le m+O(z/H)<\tfrac32 |Y| .
~~~

This makes $Y-Y$ a subgroup. For $a,b\in Y$ the two translates $Y-a,Y-b$ inside $Y-Y$ intersect in more than half the size of $Y$. Thus for every difference $d$ more than half of $Y$ can be shifted by $d$ while staying in $Y$. Applying this to $-d_1,d_2$ realizes $d_1+d_2$ as a difference. The subgroup is the full cycle by the gcd condition. So $L\le m+O(z/H)$.

All positive differences lie in $`q\{1,\ldots,L\}`$, and (4) implies $E$ meets this set. Therefore every element of $E$ is divisible by $q$. Moreover $E/q$ has at most $O(z/H)$ missing integers inside its span. Its least element is $1+O(z/H)$ because at least $m-O(z/H)$ elements are at most $L$. Thus its ordered elements $k_1,\ldots,k_m$ satisfy

~~~math
                          k_i=i+O(z/H).                              \tag{5}
~~~

We next determine the signs. For any $a<b$ in $E/q$, (2) and $|s_{bq}|>z^2$ give

~~~math
         \mathop{\mathrm{sgn}}(s_{(b-a)q})
            =\mathop{\mathrm{sgn}}(s_{aq})\mathop{\mathrm{sgn}}(s_{bq}).
~~~

For positive $u,v$ with $u+v\le m/3$ there is an $a$ with $a,a+u,a+u+v$ all in $E/q$, by the missing-integer bound. Hence the signs at multiples of $q$ multiply under addition up to $m/3$, and are $\sigma^u$ there for $`\sigma=\mathop{\mathrm{sgn}}(s_q)`$. At least one member of $E/q$ is in this range, and successive gaps in $E/q$ are smaller than $m/3$. Applying the displayed sign identity along the list gives $`\mathop{\mathrm{sgn}}(s_{k_i q})=\sigma^{k_i}`$ throughout.

By the telescoping bounds used for (3), $-\ln r_{k_i q}=2Hi+O(z^2)$. From (5) and $s_{k_i q}^2=r_{k_i q}-d_{k_i q}$ we get

~~~math
                    s_{k_i q}=\sigma^{k_i}\gamma^{k_i}(1+O(z)).
~~~

The $p$-mass off $E$ is $O(z)$ by the mass bound for bad indices and the crossing below $z$. The model law giving mass $A\gamma^{2k}$ to position $qk$ has mass $O(z)$ off $E$ as well, by (5) and the geometric tail. Since the coefficients of $R_{q,\sigma}/\gamma$ at positive indices are $-A\sigma^k\gamma^k$ at $qk$ and zero elsewhere, we obtain

~~~math
                 \|B-R_{q,\sigma}\|_2^2\ll A z .
~~~

This proves the first bound in (1).

## From coefficients to individual roots

Write $R=R_{q,\sigma}$ and $\mathcal Z=\mathcal Z_{q,\sigma}$. Averaging a Taylor series over $\mathcal Z$ keeps the coefficients at indices $qk$ with weights $(\sigma\gamma)^k$. Since both products have norm one, the model expansion gives

~~~math
  \begin{aligned}
    \|B-R\|_2^2
       &=2(1-\gamma^2)\gamma^{-1}
                          \mathop{\mathrm{Re}}\frac1q\sum_{w\in\mathcal Z} B(w),
    \\ \frac1q\sum_{w\in\mathcal Z}|B(w)|^2
       &\le \frac{\|B-R\|_2^2}{1-\gamma^2}.
  \end{aligned}                                                        \tag{6}
~~~

In the second line apply orthogonality to $B-R$ grouped by residue modulo $q$, then Cauchy–Schwarz in each group with squared weight sum at most $\sum_{k\ge0}\gamma^{2k}$.

Assign each zero $u$ to the vertex $w$ nearest in angle, breaking ties arbitrarily. Set $t=H/q$, $b_u=-\ln|u|$ and

~~~math
          m_w=\sum_{u\text{ assigned to }w} b_u/t ,\qquad
          F_w=\sum_{u\text{ assigned elsewhere}}(1-\rho(w,u)^2).
~~~

The average of $m_w$ is one. The average of $F_w$ is $O(H^2)$. Indeed

~~~math
      1-\rho(w,u)^2=\frac{(1-|w|^2)(1-|u|^2)}{|1-\bar w u|^2}.
~~~

For a zero at cyclic index distance $j\ge1$ between its assigned vertex and $w$, its angle is separated from that of $w$ by at least $\pi j/q$. The contribution is $O(t b_u q^2/j^2)$ since $b_u\le H$. Sum over the other vertices and then over the zeros, using $\sum b_u=H$.

Call a vertex exceptional if $F_w>1/2$. The fraction of exceptions is $O(H^2)$. Elsewhere the product of $\rho(w,u)$ over zeros assigned elsewhere is bounded below by an absolute positive constant, since the sum of $1-\rho^2$ is at most $1/2$. For local zeros at a vertex with $m_w\le5/4$ the sum of $1-\rho^2$ is bounded absolutely, since the denominator in the formula is at least $(1-e^{-t})^2$ and $1-\rho^2\ll b_u/t$.

At such a vertex at most one local zero has $\rho(w,u)<1/10$. Indeed

~~~math
               \rho(w,u)\ge
          \frac{|e^{-t}-e^{-b_u}|}{1-e^{-t-b_u}}
                    \ge e^{-2H}\frac{|t-b_u|}{t+b_u}
~~~

so any such zero uses more than $3/4$ of the local unit of mass $t$. All other local factors have product bounded below, using $-\ln x\ll1-x^2$ on $[1/10,1]$. Consequently at a nonexceptional vertex with $m_w\le5/4$ either $|B(w)|$ is bounded below by an absolute constant or there is a local zero with $\rho(w,u)\ll |B(w)|$. In the latter case $|1-b_u/t|\ll |B(w)|$ by the same inequality.

First apply this dichotomy at $m_w\le1$. We get $`(1-m_w)_+\ll |B(w)|`$ away from the exceptions. Since the average is one,

~~~math
         \frac1q\sum_w |m_w-1|
                    \ll H^2+\frac1q\sum_w |B(w)| .
~~~

This bounds the fraction with $m_w>5/4$. Discard those vertices and the exceptions, and use the dichotomy to match the remaining vertices whenever $|B(w)|$ is sufficiently small. Each selected zero belongs to just one vertex. By (6) this gives

~~~math
             \mathcal C\ll H^2+\frac1q\sum_w |B(w)|
                        \ll H^2+ H^{-1/2}\|B-R\|_2 .                 \tag{7}
~~~

This proves the rest of (1) and the implication from coefficient approximation to matching.

## The converse

At any matched vertex $|B(w)|\le\rho(w,u)$ by the product formula for the modulus. Thus (6) gives $`\|B-R\|_2^2\ll H\mathcal C`$. For each product the nonconstant coefficients after division by $\gamma$ have squared norm $A$ and maximum magnitude at most $A$. Factoring the difference of fourth powers and using Cauchy–Schwarz bounds the change in the sum of fourth powers by $`O(A^{5/2}\|B-R\|_2)`$. The sum for $R$ is $A^4\sum_{k\ge1}\gamma^{4k}=A^3/(2+A)$. Hence

~~~math
                    \delta\ll H^{-1/2}\|B-R\|_2\ll\sqrt{\mathcal C}.
~~~

This finishes the equivalences. At exact equality $\delta=0$ the model is exact even without an asymptotic argument. Take the least $q$ with $s_q\ne0$. Then (2) gives $F_q=s_qF_0$, so $s_{q+j}=s_q s_j$ for every $j\ge1$. All nonzero coefficients are at multiples of $q$ and the normalization gives $|s_q|=\gamma$. Thus $B=R_{q,\sigma}$ with $`\sigma=\mathop{\mathrm{sgn}}(s_q)`$.

For an irreducible reciprocal unit polynomial with no quotient of distinct roots a root of unity, this last possibility forces $q=1$, since otherwise the expanding roots have torsion quotients. The stability theorem alone allows $q$ to grow in the near-equality case.
