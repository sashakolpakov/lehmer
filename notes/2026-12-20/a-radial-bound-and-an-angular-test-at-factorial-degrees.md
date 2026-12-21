# A radial bound and an angular test at factorial degrees

The [local Tauberian criterion](a-local-tauberian-test-at-minus-one-for-the-doubling-slopes.md#the-criterion) has two requirements, control of a radial limit and control of a second difference. We can prove the radial bound by imposing a restriction inside the prime-cycle problem that preserves the full supremum. The new series is locally Hölder of **every order below one** off $+1$. To recover the gap, a one-sided estimate on a single derivative at one real point for each factorial now suffices.

## A restriction in the finite group

For an $n$-bit prime $p$ and $x\in\mathbb F_p^\times$ define

~~~math
      \delta_n(x)=\min\left\{d:\sum_{i=0}^d q_i x^i=0\bmod p,\quad
             q_i\in\mathbb Z,\quad |q_i|\le n,\quad q_d\ne0\right\}.
~~~

This can be read by testing equality of two sums with digits from $0$ through $n$. Restrict to multipliers for which $\delta_n(x)$ is a factorial, allowing $1$. For each $k\ge1$ maximize the number of consecutive distinct powers starting at $1$ contained in $B\subseteq\mathbb F_p$ over these multipliers, all $n$-bit primes and all sets with

~~~math
               |B|=\lfloor\sqrt p\rfloor,\qquad |B+B|\le 2^k |B|.
~~~

The maximum has the form $a_k n+O_k(1)$. We will prove the formula for $a_k$ below. Define

~~~math
         A(z)=\sum_{k\ge1}a_k z^k,\qquad
         B_*(r)=\frac{(1+r)^2}{r}A(-r)\qquad (0\lt r<1).
~~~

Write $h$ for the infimum of the positive log Mahler measures of algebraic units.

## The estimates

We have $\lim_{k\to\infty}a_k=(\ln2)/(2h)$, allowing infinity. Unconditionally $A$ extends continuously to the closed unit disk away from $+1$, with modulus of continuity

~~~math
                O_\epsilon\!\left(t\log^4(2/t)\right)
                        \quad (0\lt t<1,\quad |1-z|\ge\epsilon).         \tag{1}
~~~

In particular the radial limit $`B_*(1-)`$ is finite even without knowing whether the slopes are bounded.

For $j\ge3$ use $D=j!$, $m=j^3$ and put

~~~math
            T_j=D\left(\frac{e}{D}\right)^m
               \left[\left(r\frac{d}{dr}\right)^m B_*(r)
               \right]_{r=\exp(-m/D)} .
~~~

Then

~~~math
            \boxed{\displaystyle h>0\quad\Longleftrightarrow\quad
                               \sup_{j\ge3} T_j<\infty .}              \tag{2}
~~~

The test asks for an upper bound only. The same criterion holds using only the terms through degree $D$ of $`B_*`$ in this calculation. The omitted tail in $T_j$ is $o(1)$.

There is also a test involving just second differences in the radius. Put $G(z)=-(1-z)^2 A(z)/z$ with its removable value at zero, so $`G(-r)=B_*(r)`$. Write $z_t=-\exp((-t+i\omega)/D)$ and

~~~math
           R_j(\omega)=D\big(G(z_1)-2G(z_2)+G(z_3)\big).
~~~

Then

~~~math
     \boxed{\displaystyle
               h>0\quad\Longleftrightarrow\quad
        \sup_{j\ge3}\ \max_{\substack{\omega=2^l,\ l\ge0\ {\rm integral}
                                              \\ \omega\le 4j^2}}
                         |R_j(\omega)|<\infty .}                      \tag{3}
~~~

Thus (3) uses $O(\ln j)$ angles within $4j^2/j!$ of $\pi$. Both uniform estimates remain open.

## Why the factorial restriction preserves the supremum

Use the [fixed doubling theorem](the-longest-geometric-progression-in-a-set-of-small-doubling.md#the-formula). At lengths at least $n/2$, after truncation at a fixed multiple of $n$ if needed, its upper proof gives $P(x)=0$ for some primitive irreducible $P$ in a fixed finite list depending only on $k$. Then $\delta_n(x)=\deg P$ for large $n$. Indeed $P$ is itself an allowed relation. For any shorter one $Q$ the nonzero integer $`\mathop{\mathrm{Res}}(P,Q)`$ would be divisible by $p$ and of absolute value $O_k(n^{O_k(1)})$. This is impossible. The same argument applies to every polynomial used in the lower construction. The baseline uses $x=2$ of relation degree one. Consequently the slope formula there applies with just the factorial degrees.

Write $D_j=j!$ and

~~~math
  b_j=\max\left(\left\{\frac12\right\}\cup
   \left\{\frac{\ln2}{2H_\alpha}:
      \deg\alpha\mid D_j,\quad 0\lt H_\alpha<\ln2\right\}\right),
~~~

where $\alpha$ runs through algebraic units and $H_\alpha$ is the natural log of its Mahler measure. Each maximum is finite by the coefficient bounds in the slope formula.

One gets the same value using only units of degree **exactly** $D_j$. Indeed when the baseline is exceeded take a minimizing unit $\alpha$ of degree $d$ dividing $D_j$. Write $s=D_j/d$. Let $\beta^s=\alpha$ and $u=[\mathbb Q(\beta):\mathbb Q(\alpha)]\le s$. Then

~~~math
       \gamma=N_{\mathbb Q(\beta)/\mathbb Q(\alpha)}(\beta)
         \quad\text{satisfies}\quad \gamma^s=\alpha^u .
~~~

It is a nontorsion unit, and its degree divides $d$. The product over embeddings gives $H_\gamma/\deg\gamma=(u/s) H_\alpha/d$. If $u<s$ this contradicts minimality. Thus $\beta$ has degree $D_j$ and $H_\beta=H_\alpha$.

The $b_j$ increase to $(\ln2)/(2h)$ since every integer divides all sufficiently large factorials and the golden ratio gives $h<\ln2$. By [Dobrowolski's estimate](https://arxiv.org/pdf/1211.3110#page=2),

~~~math
             b_j\ll 1+\left(\frac{\ln D_j}{\ln\ln D_j}\right)^3
                  \ll j^3\qquad(j\ge3).                              \tag{4}
~~~

To use the estimate at degrees below $D_j$, use eventual monotonicity of the bound and absorb the finitely many small degrees into the constant. The exact formula is

~~~math
        a_k=\max\left\{b_{j-1},\ b_j\left(2-\frac{D_j}{k}\right)\right\}
                         \qquad (D_{j-1}\le k\le D_j,\ j\ge2).         \tag{5}
~~~

Indeed earlier degrees already have their full contribution, and later factorials are at least $2k$. In particular $a_{D_j}=b_j$.

## Locating the second differences

Put $a_0=0$ and expand $G(z)=\sum_{k\ge0}v_k z^k$, where $v_0=-a_1$ and $v_k=2a_k-a_{k-1}-a_{k+1}$ for $k\ge1$. For $j\ge4$ consider the block $D_{j-1}<k\le D_j=D$. If $b_j=b_{j-1}$ then all its coefficients vanish. Otherwise put

~~~math
         \delta=1-\frac{b_{j-1}}{b_j},\qquad
         q=\frac{D}{1+\delta},\qquad l=\lfloor q\rfloor.
~~~

The sequence is constant through $l$ in this block, follows the second term of (5) from $l+1$ through $D$, and is constant again at $D+1$. Only the indices $l,\ldots,D$ can contribute.

The coefficients at $l,l+1,D$ are $O(b_j/D)$ by the first difference bound on the increasing part. Other nonzero terms have the form

~~~math
         v_k=\frac{2b_jD}{k(k^2-1)}
                 \qquad(l+2\le k\lt D).
~~~

They decrease and are $O(b_j/D^2)$. Thus

~~~math
       \sum_{D_{j-1}\lt k\le D_j}|v_k|\ll b_j/D_j,\qquad
                   v_D=\frac{b_j}{D-1}\quad\text{if }q\le D-1.        \tag{6}
~~~

The last qualification accounts for a possible partial final step.

This proves absolute convergence of $G$ on the closed disk. For two points at distance $t$ there, apply $|z^k-w^k|\le\min(2,kt)$. Summing through the last $J$ with $D_J\le 1/t$ costs $O(t(1+J)^4)$ by (4) and (6). The remaining tail is $O((J+1)^3/D_{J+1})$ by the factorial ratios. Since $J=O(\ln(2/t))$ this proves (1) after multiplication by $-z/(1-z)^2$ away from $+1$.

We will need the following observation if $b_j\to\infty$. Infinitely many $j$ satisfy

~~~math
                      \delta>j^{-5/4}.                               \tag{7}
~~~

Otherwise the eventual product of the factors $b_j/b_{j-1}=1/(1-\delta)$ converges. At those indices $D-q\ge D/(2j^{5/4})$. The two terms near the start are therefore separated from the last index by many more than $D/j^{3/2}$ positions.

## Evaluating the derivative

Set $w(u)=u\exp(1-u)$ for $u\ge0$. Then $0\le w\le1$ with unique maximum at one, and

~~~math
                   T_j=D\sum_{k\ge1}(-1)^k v_k\, w(k/D)^m .
~~~

All earlier blocks together contribute at most $D(e/j)^m\sum |v_k|=o(1)$. The next nonzero coefficients beyond $D$ have indices at least $D_{j+1}/2-1$. Since $w$ decreases beyond one, their entire tail contributes $o(1)$ as well, even after the factor $D$. Thus if the $b_j$ are bounded then $T_j=O(1)$ by (6).

If they diverge, use (7). On $1/3\le u\le1$ we have $w(u)\le\exp(-(1-u)^2/2)$ by the log series. At the two possible starting indices the $m$-th powers are consequently $O(\exp(-c\sqrt j))$ for some absolute $c>0$. The other terms strictly before $D$ cost at most

~~~math
       O\left(\frac{b_j}{D}\sum_{h\ge1}
                    \exp\left(-\frac{m h^2}{2D^2}\right)\right)
                          =O(b_j/\sqrt m).
~~~

The last term contributes $D b_j/(D-1)$ since $D$ is even. Thus $T_j=(1+o(1))b_j$ along (7), proving (2).

## Using only three radii

Now put $W(u)=e^{-u}(1-e^{-u})^2$. We have

~~~math
       R_j(\omega)=D\sum_{k\ge0}v_k(-1)^k e^{i\omega k/D} W(k/D).
~~~

All earlier blocks have total contribution $O(b_j/j)$, since $W(u)\le u^2$ and $\sum_{l<j} b_l D_l\ll b_j D_{j-1}$. All later blocks contribute $o(1)$ by (4), (6) and $W(u)\le e^{-u}$. Indeed their total after scaling by $D$ is at most a constant times $\sum_{l>j} l^3(D/D_l)\exp(-D_l/(3D))$. Thus bounded $b_j$ give (3) by (6).

Suppose $b_j\to\infty$ and take (7). Uniformly for $0\le\omega\le 4j^2$ we have

~~~math
 R_j(\omega)
     = b_j W(1)e^{i\omega} + u_j e^{i\omega l/D}+o(b_j),
          \qquad u_j\in\mathbb R.                                    \tag{8}
~~~

In fact the two terms at $l,l+1$ can be grouped at $l$ at a cost $O(b_j j^2/D)$ by (6), keeping their real signed weights. The terms from $l+2$ through $D-1$ contribute $O(b_j/D)$ by summation by parts. Their scaled amplitudes $D v_k W(k/D)$ have supremum and total variation $O(b_j/D)$ by the decreasing formula for $v_k$ and bounded derivative of $W$ on $[0,1]$. Partial sums of $(-e^{i\omega/D})^k$ are uniformly bounded here. This proves (8).

Choose the first power of two $\omega\ge1$ with $\omega(1-l/D)\ge1/2$. It is at most $4j^2$ since $1-l/D\ge1/(2j^{5/4})$, and $\omega(1-l/D)\le1$. Multiply (8) by $e^{-i\omega l/D}$ and take imaginary parts. The starting terms disappear, leaving

~~~math
               |R_j(\omega)|\ge b_j W(1)\sin(1/2)-o(b_j).
~~~

This proves (3). Both tests detect the endpoint growth even when the start of an increase and its endpoint occupy a vanishing fraction of the factorial block.
