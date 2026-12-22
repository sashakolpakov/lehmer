# A degree bound from universal binary containment

Take an $n$-bit prime $p$ and $x$ of order above $p^{1/3}$. Let $`A_k(u)`$ consist of the binary sums on $1,u,\ldots,u^{k-1}$ and $`D_k(u)`$ of the sign sums on those powers with total sign zero. Suppose

~~~math
 n=rN,\qquad m=N+B,\qquad r\ge2,\qquad B\ge0,\qquad
                  c A_n(x)\subseteq D_m(x^r),\qquad c\ne0 .          \tag{1}
~~~

These are integer lengths and strides. The scalar may depend arbitrarily on the input. We allow $r(B+1)\ln n=o(n)$ as $n\to\infty$. This includes the [factorial test with growing padding](one-difference-represents-every-word-on-a-short-progression.md#back-to-one-prime-cycle).

There are two restrictions. The first bounds the degree even for a single representation of each target. The second treats many representations. It charges the number of distinct targets **and** a bias shared by their signings.

## The finite list at fixed padding

Use the [lift of the whole containment](the-order-forced-by-a-universal-difference.md#lifting-the-whole-containment). For large inputs we have a nontorsion algebraic unit $\alpha$ of degree $d$ reducing to $x$, and a single lift $`c_0`$ representing the action of $c$ on the entire binary box. Write

~~~math
 \gamma=\alpha^r,\quad H=\ln M(\alpha),\quad
 O=\mathbb Z[\alpha],\quad O_r=\mathbb Z[\gamma],\quad
 I=[O:O_r],\quad Q=\text{minimal polynomial of }\gamma .
~~~

Here $d=O(B+1)$ and $`nH\le\ln|A_n(x)|+O((B+1)\ln n)`$. In particular $rH\le\ln2+o(1)$. The lifted targets $`c_0,c_0\alpha`$ belong to $\mathbb Q(\gamma)$ and $`c_0\ne0`$, so $\mathbb Q(\gamma)=\mathbb Q(\alpha)$. Thus $I$ is finite.

Put

~~~math
     E_n=(rB-1)H-d\ln r-\ln|Q(1)|-2\ln I+d\ln(1+B/N).
~~~

Then

~~~math
                 \boxed{E_n>0,\qquad
                 d\le(\ln2+o(1))\frac B{\ln r}.}                      \tag{2}
~~~

For fixed $r,B$ every sufficiently late witness belongs to the following finite list of minimal polynomials, with the inequalities tested at a root $\alpha$.

~~~math
 \boxed{\begin{aligned}
    0\lt H&<\frac{\ln2}{r},
    \\ d\ln r+\ln|Q(1)|+2\ln I&<(rB-1)H,
    \\ d&<\left(B-\frac1r\right)\frac{\ln2}{\ln r}.
 \end{aligned}}                                                       \tag{3}
~~~

The absolute coefficient at degree $i$ is bounded by $2\binom di$. An empty list excludes (1) at all sufficiently large lengths for these $r,B$. A nonempty list gives necessary conditions only.

## Keeping the center of the binary interval

For an embedding sending $\alpha$ to $z$ write $`c_z`$ for the image of $`c_0`$, and put $`R=|z|`$, $`S_k(R)=\sum_{i=0}^{k-1} R^i`$. The following finite inequality uses the uncentered input alphabet.

~~~math
          |c_z|\left(S_n(R)+\left|\sum_{i=0}^{n-1}z^i\right|\right)
                           \le 2S_m(R^r).                             \tag{4}
~~~

Indeed for real numbers $`b_i`$ the maximum absolute subset sum is $`(\sum_i|b_i|+|\sum_i b_i|)/2`$. Take $`b_i=\Re(e^{i\theta}c_z z^i)`$. Project the signs in the same direction and bound the absolute projection of each sign separately. Average over $\theta$. The average of $`|\Re(e^{i\theta}v)|`$ is $`2|v|/\pi`$, giving (4).

Since $z\ne1$, the second sum in (4) has modulus at least $`S_n(R)|R-1|/|z-1|`$. Also

~~~math
   \frac{S_m(R^r)}{S_N(R^r)}
        \le(1+B/N)\max(1,R)^{rB}.
~~~

For $R\le1$ compare averages of a decreasing sequence. For $R>1$ reverse the lists. Since $`S_n(R)=S_N(R^r)S_r(R)`$ we obtain

~~~math
 |c_z|\le
 \frac{2(1+B/N)\max(1,R)^{rB}}
      {S_r(R)(1+|R-1|/|z-1|)}.                                       \tag{5}
~~~

The denominator satisfies

~~~math
  S_r(R)(1+|R-1|/|z-1|)
   \ \ge\ r R^{(r-1)/2}\exp(|\ln R|/2).
~~~

Indeed with $`t=|\ln R|/2`$ the normalized geometric sum is $\sinh(rt)/(r\sinh t)\ge\cosh t$ by monotonicity of $\sinh u/u$, with the continuous value at zero. The other factor is at least $1+\tanh t$.

Multiply (5) over all conjugates, counting complex conjugates separately. We have $\prod R=1$ and $`\sum|\ln R|=2H`$. Moreover

~~~math
                       |\mathrm{Norm}(c_0)|\ge2^d|Q(1)|I^2.
~~~

This is the [conductor calculation (6)](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#the-lattice-forced-by-the-stride). The same proof works for bits since zero and all individual powers occur among the inputs. Subtract a balanced return from the signing of each $`c_0\alpha^i`$ to obtain $`c_0 O\subseteq2(\gamma-1)O_r`$.

Together these estimates give $`E_n\ge0`$. For $B=0$ this is impossible. For $B>0$ the geometric average comparison is strict at every $R\ne1$, giving $`E_n>0`$. The degree estimate follows by $rH\le\ln2+o(1)$ and $B/N=o(1)$.

At fixed $r,B$ there are only finitely many polynomials already by (2) and bounded measure. Along a recurring one $rH\le\ln2$, with equality impossible since $M(\alpha)$ is a unit up to sign, being a product of conjugates up to sign. Let $N\to\infty$ in the product estimate to get $`d\ln r+\ln|Q(1)|+2\ln I\le(rB-1)H`$. Equality is impossible since it makes the unit $M(\alpha)^{rB-1}$ equal to an integer at least $r^d$. This proves (3).

## Distinct targets with a common projection bias

Suppose each target in (1) has at least $L\ge1$ distinct balanced signings. Put $`W=A_N(x^r)`$. For any conjugate $z$ define

~~~math
 \begin{aligned}
   q_z&=\frac{|c_z| S_n(R)}{2 S_m(R^r)},\qquad
   v_z=\frac{2(r-1)}{\pi r}q_z,\qquad
   T_z=\frac{S_m(R^r)^2}{S_m(R^{2r})},
   \\ \psi(t)&=\frac1{2\pi}\int_0^{2\pi}\ln\cosh(t\cos\theta)\,d\theta .
 \end{aligned}
~~~

Then

~~~math
 \boxed{\displaystyle
 m\ln2-\ln(L|W|)
 \ge\sup_{t\ge0}\left[t v_z S_m(R^r)-
              \sum_{j=0}^{m-1}\psi(t R^{rj})\right]
 \ge T_z v_z^2 .}                                                     \tag{6}
~~~

Among the $r$ residue classes of input positions choose a class $C$ minimizing $`\sum_{i\in C}R^i`$. This weight is at most $`S_n(R)/r`$. For each direction $\theta$ fix the input bits outside $C$ equal to one where $`b_i=\Re(e^{i\theta}c_z z^i)>0`$ and zero otherwise. On $C$ use all distinct readings once each. There are $`|W|`$ of them since that row is a nonzero dilate of $W$. All the resulting targets are different, and their signings are disjoint families.

By complementation, averaging over these distinct readings gives exactly the center of the free row. This uses the agreement of the lifted and modular readings. The mean projection of the targets is therefore

~~~math
     F(\theta)=\sum_{i\notin C}(b_i)_+ + \frac12\sum_{i\in C}b_i .
~~~

Set $`a_j=\Re(e^{i\theta}z^{rj})`$. For each target take $L$ signings, rounding up to the next integer if necessary and weakening the final bound back to $L$. By Jensen, summing $`\exp(t\sum_j a_j\sigma_j)`$ over these disjoint families and comparing with all sign words gives

~~~math
   \ln(L|W|)+t F(\theta)\le m\ln2+\sum_{j=0}^{m-1}\ln\cosh(t a_j)
                       \qquad(t\ge0).
~~~

The angular mean of $F$ is at least $`(1-1/r)|c_z| S_n(R)/\pi=v_z S_m(R^r)`$. Average the inequality over directions and optimize. Finally $\ln\cosh u\le u^2/2$ gives $\psi(t)\le t^2/4$, yielding the last inequality in (6).

There is also a restriction on competing signings. For each direction sample a target uniformly from this family and then one of its signings uniformly. Let $`u_j(\theta)`$ be the mean of sign $j$ in this experiment. With angle brackets for angular averaging, Cauchy–Schwarz gives

~~~math
     v_z S_m(R^r)\le \left\langle\sum_j a_j u_j\right\rangle
       \le \sqrt{\frac{S_m(R^{2r})}2\left\langle\sum_j u_j^2\right\rangle}.
~~~

For two independent draws in the same direction their mean Hamming distance, averaged over the direction, is therefore at most $`m/2-T_z v_z^2`$. The same bound holds if they share a target and are independent conditional on it, by Jensen applied to each conditional sign mean.

## A multiplicity cost beyond the support count

Let $\nu$ count the neutral conjugates. Put $`D=\ln2-\ln(L|W|)/m`$. Then

~~~math
 \boxed{\begin{aligned}
 D&\ge\frac{4(r-1)^2}{\pi^2r^2}
                \frac{\exp(-2(E_n+H)/d)}{1+mrH/d},
 \\ D&\ge\frac{4(r-1)^2}{\pi^2r^2}\exp(-2E_n/\nu)
                  \qquad (\nu>0).
 \end{aligned}}                                                       \tag{7}
~~~

Indeed $`\prod_z q_z\ge\exp(-E_n-H)`$ by the norm inequality, the geometric average comparison and $`S_r(R)\ge r R^{(r-1)/2}`$. With $`u=r|\ln R|/2`$ we have

~~~math
       T_z=\frac{\tanh(mu)}{\tanh u}\ge\frac m{1+mu},
~~~

including the continuous value at zero. Use $t/(1+t)\le\tanh t\le t$ for $t\ge0$. The arithmetic mean of the denominators $1+mu$ is $1+mrH/d$. Taking geometric means of the bounds $`mD\ge T_z v_z^2`$ proves the first line of (7).

For each neutral conjugate (5) reads $`|c_z|\le2m/n`$ and its ratio to this upper bound is $`q_z`$. If their largest ratio is $\kappa$, the product estimate for (2) gains $\kappa^\nu$, so $`E_n+\nu\ln\kappa\ge0`$. Apply (6) at a maximizing conjugate, where $`T_z=m`$. This proves the second line.

By (1), $`|A_n(x)|\le2^B|W|`$ since a sign reading is a translate of twice a bit reading and the last $B$ positions cost at most $2^B$ choices. Hence the support cost $`\ln|W|/m`$ is at least $rH-O(r(B+1)\ln n/n)$. For a fixed source with a neutral conjugate and fixed padding, (7) adds a strictly positive cost in the exponent. The estimates leave open the case of unbounded padding as the stride or the source varies.
