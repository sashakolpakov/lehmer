# From one short orbit to simultaneous prescriptions

A single short orbit forces translated inverse pairs at the **same prime** after shortening the length and increasing the radius. In fact one can make any fixed number of rational functions short together if their span contains no nonzero constants and the target lengths are short enough. There is a finite lower bound, and for independent functions we obtain an asymptotic count for the actual balls. The parameter can be required to have a specified multiplicative order or to lie in a specified interval of powers.

## Statement for one input

Write $p$ for an odd prime, $n=\lceil\log_2 p\rceil$, $b=\ln p$ and

~~~math
      \|r\|_{x,j}^2=\sum_{a=0}^{j-1}\left\|\frac{r x^a}{p}\right\|^2,
      \qquad A_x(j,T)=\{r\in\mathbb F_p^\times:\|r\|_{x,j}\lt T\},
~~~

where the inner norm is distance to the nearest integer. Fix an integer $K\ge2$. Take $x$ of order at least $n$, $L=Kn$ and $1\le h\le n^{1/3}$. Suppose

~~~math
                      A_x(L,p^{-1/h})\ne\varnothing.                  \tag{1}
~~~

Choose positive fractions $\kappa_1,\ldots,\kappa_m$, and put

~~~math
           j_i=\lfloor\kappa_i L\rfloor,\quad T_i=p^{-\kappa_i/h},
                \qquad s=\sum_i\kappa_i .
~~~

Let $R_i\in\mathbb F_p(Z)$ be nonconstant rational functions of total degree $D=\sum_i\deg R_i$, where a rational function has degree the maximum of the degrees of its relatively prime numerator and denominator. Assume their linear span over $\mathbb F_p$ contains no nonzero constants. Count parameters $z\in C\subseteq\mathbb F_p^\times$ for which all values exist and

~~~math
                            R_i(z)\in A_x(j_i,T_i)
                              \qquad(1\le i\le m).                    \tag{2}
~~~

Take $C$ to be the full group, a coset of a subgroup, all elements of one exact order, or an interval of consecutive powers of an element, without repetitions. More generally one can take any nonempty $C$ with $W(C)=p^{o(1)}$ as defined below. Suppose for some fixed $\epsilon>0$ that

~~~math
     |C|\ge p^{1/2+s+\epsilon},\qquad D=p^{o(1)},\qquad
     mh\ln n=o(n),\qquad
     \min_i\kappa_i\, b/h\ge(h+3)\ln 2 .
~~~

Then for every sufficiently large such input, the count $N$ satisfies

~~~math
                        N\ge |C|p^{-s-o(1)} .                         \tag{3}
~~~

For fixed fractions of sum below $1/2$, fixed $m$ and $C=\mathbb F_p^\times$, the size and fraction conditions hold automatically for sufficiently small fixed $\epsilon$. All coefficients can be chosen after seeing the prime, the multiplier and the initial orbit. The same is true of the set $C$ within the indicated families.

If the functions are linearly independent modulo constants, there is a more precise formula. The construction below gives one polynomial $P$ from (1), of degree $d\lt h$, and explicit Gram determinants $e^{2F_j}$ depending only on $P,j$. With $V_d$ the volume of the Euclidean unit ball in dimension $d$,

~~~math
   \boxed{\displaystyle
         N=(1+o(1))\,|C|\prod_{i=1}^m V_d T_i^d e^{-F_{j_i}} .}         \tag{4}
~~~

Thus the main term is independent of the functions under this hypothesis. The errors are uniform subject to the displayed bounds, with the little-oh quantities tending to zero as stated there.

In particular take $R_1(Z)=Z+u$, $R_2(Z)=v+w/Z$ for arbitrary $u,v$ and $w\ne0$. The count for the full group is exactly the number of ordered pairs $r_i\in A_x(j_i,T_i)$ with $(r_1-u)(r_2-v)=w$. A single orbit in (1) gives at least $p^{1-2\kappa-o(1)}$ such pairs when both fractions equal any fixed $0\lt\kappa\lt1/4$. This gives an implication at each prime in the setting of the [inverse-pair criterion](multiplicative-energy-of-gaussian-lifts-at-one-prime.md#one-missing-inverse-pair-would-suffice).

## A finite bound for arbitrary inputs

Use the same prime for all conditions, but allow different multipliers $x_i$, lengths $L_i$, ranks and radii. For each $i$ suppose we are given $x_i,\xi_i\in\mathbb F_p^\times$ with

~~~math
   L_i\ge2\log_2 p,\quad
   1\le h_i\le\min\{\varphi(\mathop{\mathrm{ord}}_p x_i),L_i/2\},
   \qquad \delta_i=\|\xi_i\|_{x_i,L_i}\lt p^{-1/h_i}.
~~~

The [Hankel determinant estimate (7)](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-determinant-from-one-orbit) gives an integer $t_i\lt h_i$ and a monic irreducible polynomial $P_i$ of degree $d_i$ with $P_i(x_i)=0\bmod p$ and constant term $\pm1$. Writing $H_i=\ln M(P_i)$, it gives

~~~math
        1\le d_i\le t_i,\qquad (L_i-2t_i)H_i+t_i\ln(1/\delta_i)\le b,
                      \qquad H_i\lt b/L_i.                           \tag{5}
~~~

For one such polynomial omit the subscripts. Write $v_a$ for the coefficient column of $X^a$ in the power basis modulo $P$ and put

~~~math
           G_j=\sum_{a=0}^{j-1}v_a v_a^{\mathsf T},\qquad
                      F_j=\tfrac12\ln\det G_j \quad(j\ge d).
~~~

The [determinant bounds (8)](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#bounds-before-and-after-the-transition) give

~~~math
                 (j-d)H\le F_j\le (j-1)H+\tfrac d2\ln j.
~~~

Use arbitrary target lengths $j_i\ge d_i$ and radii $0\lt T_i\le1$. Define

~~~math
 \begin{aligned}
            c_i&=F_{j_i}(P_i)+d_i\ln(2\sqrt{d_i}/T_i)
               \\ &\le b\max\left\{\frac{j_i-1}{L_i-2t_i},
                                 \frac{h_i\ln(1/T_i)}{b}\right\}
                          +d_i\ln(2\sqrt{j_i d_i}).
 \end{aligned} \tag{6}
~~~

For the inequality use (5) and $d_i\le t_i$. The maximum arises because (5) bounds the sum of the height and radius terms. For an estimate using just the inputs, when $h_i\lt L_i/2$ one may increase $t_i,d_i$ to $h_i$ in the last line. Shorter target lengths can always be raised to $d_i$ for a lower bound.

For any nonempty $C\subseteq\mathbb F_p^\times$ put

~~~math
    W(C)=\frac1{p-1}\sum_{\chi}
                        \left|\sum_{z\in C}\overline{\chi(z)}\right|
~~~

over all multiplicative characters. With $D\lt p$ and the span assumption above, count (2) using the corresponding $x_i$. Then

~~~math
      \boxed{\displaystyle
             N\ge |C|\exp\left(-\sum_i c_i\right)
                                  -6D\sqrt p\, W(C) .}               \tag{7}
~~~

This bound applies at every prime under the finite assumptions above.

### Character sums with a restricted parameter

Use normalized additive Fourier coefficients so that $f(r)=\sum_a\widehat f(a)e_p(ar)$ with $e_p(u)=\exp(2\pi\mathrm i u/p)$. Let $\Omega$ be the set of nonzero $z$ at which every $R_i$ is defined and nonzero. For arbitrary functions $f_i$ on the additive group,

~~~math
 \begin{aligned}
  \sum_{z\in C\cap\Omega}\prod_i f_i(R_i(z))
      &=|C|\sum_{a:\,\sum_i a_iR_i=0}\prod_i\widehat f_i(a_i)
                                                                +E,
                 \\ |E|&\le6D\sqrt p\,W(C)\prod_i\|\widehat f_i\|_1 .
 \end{aligned} \tag{8}
~~~

Indeed expand the $f_i$. For a frequency tuple giving the zero rational function, the parameter sum differs from $|C|$ by at most $2D$ because we omit zeros and poles. We have $W(C)\ge1$ by multiplicative Fourier inversion. For each other tuple the function $U=\sum_i a_iR_i$ is nonconstant and has degree at most $D$, by using a common denominator. It has a pole over the algebraic closure, possibly at infinity, of order strictly between zero and $p$. Thus it cannot be a constant plus a scalar multiple of $g^p-g$.

Expand the indicator of $C$ in multiplicative characters. The [mixed Weil bound, Mérai, Shparlinski and Winterhof, Lemma 3.1](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9), applied with multiplicative argument $Z$ and additive argument $U$, bounds each complete sum by $2(1+D)\sqrt p$. Here multiplicative characters vanish at zero, including the principal character. Deleting any further zeros and poles costs at most $2D$. This gives (8).

For a coset, $W(C)=1$ by orthogonality. For elements of exact order $q\mid p-1$, Möbius inversion over the subgroups gives $W(C)\le2^{\omega(q)}=p^{o(1)}$, with $\omega$ counting distinct prime factors. The last estimate follows from $q\ge\omega(q)!$. For an interval of powers of an element of order $q$, restricting the characters to that subgroup gives each character equally often. Thus $W(C)$ equals the normalized Fourier norm of an interval in the group of order $q$. The frequency $a$ with $1\le a\le q/2$ has unnormalized coefficient of magnitude at most $q/(2a)$ by the geometric sum. Pair opposite frequencies to get $W(C)\ll1+\ln q$.

### Lower functions supported on short orbits

For each coordinate separately, again suppress the subscript and let

~~~math
     X_0=(1,x,\ldots,x^{d-1})^{\mathsf T},\quad
     \Lambda=\mathbb Z^d+\mathbb Z X_0/p,\qquad
     |y|_j^2=y^{\mathsf T}G_j y .
~~~

Take integer representatives in $X_0$. The covolume in this metric is $e^{F_j}/p$. Each $y\in\mathbb Z^d+rX_0/p$ gives a real sequence $v_a^{\mathsf T}y$ lifting $rx^a/p$ modulo one, since $P(x)=0\bmod p$. Its Euclidean length through $j$ terms is $|y|_j$.

Let $B$ be the set of residues, including zero, with some lift of length strictly below $T/2$. In orthonormal coordinates take a half-open cube of side $T/(2\sqrt d)$. A translate contains at least $p e^{-F_j}(T/(2\sqrt d))^d$ lattice points by averaging over a fundamental domain. Subtract one point from all of them. The differences have length strictly below $T/2$ and distinct residues, since the difference of any two original points has length below one and a nonzero integer vector has length at least one from $G_j\succeq I$. Hence $|B|/p\ge e^{-c}$ with $c$ as in (6).

Now take

~~~math
                       f(r)=\frac{|B\cap(B+r)|}{|B|}.
~~~

This function is between zero and one, and a nonzero residue in its support belongs to $A_x(j,T)$ by subtraction of lifts. Its Fourier coefficients are nonnegative, with sum $f(0)=1$ and constant coefficient $|B|/p$. In (8) retain just the tuple of zero frequencies for a lower bound. This proves (7), including when the functions have homogeneous linear relations.

To obtain (3), use the same initial orbit in all coordinates. We have $`\varphi(\mathop{\mathrm{ord}}_p x)\ge\sqrt{n/2}\ge h`$ eventually, by the prime factorization inequality $\varphi(r)^2/r\ge1/2$. The lower bound on the fractions gives $j_i\ge d$ since $L/b\ge2/\ln2$. By (6),

~~~math
              \sum_i c_i\le sb+O_K(mh\ln n)=sb+o(b).
~~~

The error in (7) is $p^{1/2+o(1)}$. This proves (3).

## Counting the sharp balls

We give the upper and lower comparison leading to (4). For one input and one target suppose

~~~math
              d\le j\le L-d+1,\qquad
              2^d e^H \max(\delta,3T/2)\lt1 .
~~~

For $0\lt u\le3T/2$, put $`B(u)=A_x(j,u)\cup\{0\}`$. Then

~~~math
          |B(u)|=\#\{y\in\Lambda:|y|_j\lt u\}.                        \tag{9}
~~~

Indeed any lift of length below $u$ coincides with the centered sequence since $u\lt1/2$. Conversely the centered sequence of a residue in $B(u)$ satisfies the recurrence $P$ exactly. Each recurrence expression is an integer since $P(x)=0\bmod p$, of modulus at most $`\|P\|_1 u\lt1`$, using $`\|P\|_1\le2^d e^H`$ by expansion over the roots. Its first $d$ entries therefore give the required vector. The identical argument applies to the original length $L$ and radius just above $\delta$.

The first $d$ consecutive shifts of the initial sequence, each restricted to length $j$, give $d$ lattice vectors of norm at most $\delta$. They are independent. Their initial columns are $y,(A^{\mathsf T})y,\ldots,(A^{\mathsf T})^{d-1}y$, where $y$ is the initial nonzero rational column and $A$ is the matrix of multiplication by $X$ modulo $P$. A dependence would give a rational polynomial of degree below $d$ annihilating $y$, impossible by irreducibility of $P$.

Consequently the covering radius of $\Lambda$ is at most $`\rho=\sqrt d\,\delta/2`$. To see this, expand any point in that basis of the ambient space and round the coefficients independently to adjacent integers, preserving their expectations. Each resulting coefficient error has variance at most $1/4$, so the expected squared distance is at most $d\delta^2/4$. Comparing volumes using nearest-point cells in (9) gives

~~~math
       p e^{-F_j} V_d (u-\rho)_+^d
                \le |B(u)|\le p e^{-F_j} V_d (u+\rho)^d .              \tag{10}
~~~

Fix $0\lt\eta\lt1/2$ and use unnormalized convolution on $\mathbb F_p$. Set

~~~math
             f_\pm=\frac{\mathbf1_{B((1\pm\eta)T)}
                                *\mathbf1_{B(\eta T)}}{|B(\eta T)|}.
~~~

By the triangle inequality $f_-\le\mathbf1_{B(T)}\le f_+$. Their constant Fourier coefficients are $|B((1\pm\eta)T)|/p$. By Cauchy–Schwarz and Parseval,

~~~math
          \|\widehat f_\pm\|_1
                \le\sqrt{\frac{|B((1\pm\eta)T)|}{|B(\eta T)|}}
                \le (1+2(1+\eta)/\eta)^{d/2}.                        \tag{11}
~~~

For the last inequality select a maximal $\eta T$-separated subset of the lattice points in the larger ball in (9). Disjoint balls of radius $\eta T/2$ about these points give the claimed packing bound on the size of the subset. Each lattice point in the original ball is strictly within $\eta T$ of a selected point, giving the ratio bound.

Return to the parameters of (4). The length and radius requirements of (9) hold for all large $n$, by $\kappa_i\lt1/2$, (5), $d\lt h$ and the lower bound on the fractions. Take $\eta=n^{-3}$. Since $`\rho/T_i\le\sqrt h\,p^{-1/(2h)}/2`$,

~~~math
        \sum_i d(\eta+\rho/T_i)=o(1).
~~~

Only the zero tuple contributes to the main term in (8) by independence modulo constants. Use (10) in this term with $f_-$ and $f_+$ respectively in every coordinate. Both give the right side of (4). The error in (8) is at most $p^{1/2+o(1)}$ by (11) and $md\ln n=o(n)$. The main term dominates it by (6) and $V_d\ge(2/\sqrt d)^d$, the volume of an inscribed cube. This proves (4).

## Prescribing several products at once

For example let $a_1,\ldots,a_k$ be distinct elements of $\mathbb F_p$ and prescribe arbitrary $v_i,w_i$ with $w_i\ne0$. In addition to $Z$, take all the functions

~~~math
                       v_i+\frac{w_i}{Z-a_i}.
~~~

They are independent modulo constants by their distinct finite poles and the pole of $Z$ at infinity. Hence (3)–(4) count solutions in which the **same** short $z$ has short partners $s_i$ with

~~~math
                         (z-a_i)(s_i-v_i)=w_i
                                   \qquad(1\le i\le k).
~~~

Taking $a_i=v_i=0$ for a single partner and $w_i=1$ gives the inverse pair. One can also include any distinct powers $Z^2,\ldots,Z^q$, by comparing polynomial parts. For the full group the only restriction on a fixed list of these conditions and fixed positive fractions is that the fractions sum to less than $1/2$.

In the other direction, suppose even one such list of prescribed products has no solutions at the indicated shorter lengths and enlarged radii. Then (3) rules out the original short orbit at that prime. The finite form (7) allows the same inference whenever its right side is positive. The argument does not establish that a missing prescription always exists.
