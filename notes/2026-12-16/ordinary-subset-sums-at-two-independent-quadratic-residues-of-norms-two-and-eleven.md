# Ordinary subset sums at two quadratic residues of norms two and eleven

Let $p>11$ be prime. Choose $y\in\mathbb F_p$ and an integer $L\ge1$ satisfying

~~~math
                 y^2-y+2=0,\qquad y^L=1+2y.
 \tag{1}
~~~

Put $n=\lceil\log_2 p\rceil$. The following statements use the ordinary binary sums $\sum_{j=0}^{n-1}\epsilon_j x^j$ at $x=y^u$.

* Fix constants $C,U>0$. If $n\le L\le Cn$, $1\le u\le UL$ and $\gcd(u,L)=1$, then at every sufficiently large such prime a set of at least $n/[8C(1+U\log_2 11)]-O_{C,U}(1)$ of the original positions has all its binary sums distinct modulo $p$. In particular the peak probability of the full fair binary word is exponentially small in $n$. The stride $u$ can be proportional to $L$.
* If $L=n+o(n)$ with $L\ge n$ and $u=o(n)$, still with $\gcd(u,L)=1$, then every mask $I\subset\{0,\ldots,n-1\}$ has peak probability at most $2^{-|I|}\exp(O(1+L-n+u))$. In particular the full word has at least $p^{1-o(1)}$ distinct endpoints.

The roots underlying (1) belong to the order $O=\mathbb Z[\beta]$, where $\beta=(1+\sqrt{-7})/2$, and $c=1+2\beta$. Their norms are $2$ and $11$. Thus no nontrivial integer powers of $\beta$ and $c$ agree up to a root of unity. The estimates below use their simultaneous reduction, including when the resulting field element $x$ has a large multiplicative order.

## Selecting positions by the two exponents

Take any nonempty mask $I$ of nonnegative positions, and fix an integer $a$. Write

~~~math
          uj-a=Lq_j+s_j,\qquad 0\le s_j<L.
~~~

For $1\le h\le L$ keep the set $J=\{j\in I:s_j<h\}$. Assume it is nonempty and its $s_j$ are distinct. Put $k=|J|$, $q_*=\min_{j\in J}q_j$, $v=\max_{j\in J}q_j-q_*$, and

~~~math
         V=\frac{2^{h/2}11^{v/2}}{\sqrt2-1}.
~~~

Then the maximum probability of any endpoint of the fair word on $I$ is bounded by

~~~math
      2^{-k}\inf_{t>0}
                 e^{\pi tV^2}\vartheta_{-7}(pt)
        \ \le\ C_0\,2^{-k}(1+V^2/p),\qquad
      \vartheta_{-7}(s)=\sum_{a,b\in\mathbb Z}e^{-\pi s(a^2+ab+2b^2)} .
 \tag{2}
~~~

Here $C_0$ is absolute. If $2V<\sqrt p$, all $2^k$ sums on $J$ are distinct modulo $p$.

To prove this, multiply the selected weights by the common nonzero scalar $y^{-a}(1+2y)^{-q_*}$. They become the reductions under $\beta\mapsto y$ of the algebraic integers

~~~math
                       \beta^{s_j}c^{q_j-q_*}\qquad(j\in J).
~~~

The element $1+2y$ is nonzero since its norm is eleven. The $2^k$ binary combinations in $O$ are different. In the difference of two words, factor out the smallest occupied power of $\beta$. What remains reduces to a nonzero element modulo $\beta O$, since $c\equiv1\bmod\beta$ and the exponents $s_j$ are distinct. All combinations have complex absolute value at most $V$ by the geometric series in $\sqrt2$. Conditioning on the bits in $I\setminus J$ preserves an upper bound for the largest atom.

## The theta reciprocity at the marked residue

The actual reduction kernel $\mathfrak p=\{a+b\beta:a+by=0\bmod p\}$ is an ideal of index $p$. The ring $O$ is norm Euclidean. Rounding the imaginary coordinate in units of $\sqrt7/2$ and then the remaining real coordinate in units of one leaves squared error at most $7/16+1/4<1$. Thus $\mathfrak p=\pi_p O$ and $|\pi_p|=\sqrt p$ by the index. In particular the distance between distinct points of any one residue class is at least $\sqrt p$. This proves the injectivity assertion in (2).

For a residue $z$, let $w_z\in O$ represent it. The number of selected combinations reducing to $z$ is at most

~~~math
  e^{\pi tV^2}\sum_{w\in w_z+\mathfrak p}e^{-\pi t|w|^2}.
~~~

Poisson summation on $\mathfrak p$ expresses the sum as

~~~math
 \frac{1}{t\,{\rm area}(\mathfrak p)}
 \sum_{\xi\in\mathfrak p^*}e^{-\pi|\xi|^2/t}
                         e^{2\pi i\langle \xi,w_z\rangle}.
~~~

The phases record the specified residue. Taking their absolute values gives the centered sum $\vartheta_{-7}(pt)$. This binary quadratic theta series satisfies the exact inversion

~~~math
       \vartheta_{-7}(s)=\frac{2}{s\sqrt7}\,
                                  \vartheta_{-7}\bigl(4/(7s)\bigr).
~~~

Indeed the determinant of the real Gram matrix for $a^2+ab+2b^2$ is $7/4$, and its inverse is $4/7$ times the same form after an integral change of basis. It follows from monotonicity and inversion that $\vartheta_{-7}(s)\ll1+s^{-1}$. Taking $t=V^{-2}$ proves (2). With the nome $e^{2\pi iz}$ the corresponding theta series is a weight-one modular form at level seven. [Theta series of binary quadratic forms](https://www.math.mcgill.ca/goren/GS/Thetas.pdf#page=10)

## The two growth estimates

For $I=\{0,\ldots,m-1\}$ with $m\le L$ and $\gcd(u,L)=1$, all $s_j$ are distinct. Averaging over $0\le a<L$ gives a choice with $k\ge mh/L$. Whatever the choice, $v\le\lceil u(m-1)/L\rceil$. For the first assertion take

~~~math
 h=\lfloor n/2\rfloor,\qquad
 m=\left\lfloor\frac{n}{4(1+U\log_2 11)}\right\rfloor .
~~~

Then $\log_2(4V^2)\le3n/4+O(1)<\log_2 p$ for large $p$. This gives the stated number of fully independent positions. To prove the second assertion take $h=L$, $a=0$ and the entire mask. All its residues $s_j$ are distinct and $v\le u$. The last estimate in (2) yields the claimed peak bound. Empty masks satisfy it directly.

## A primitive-root instance

At $L=184$ the integer $N(\beta^{184}-c)$ is twice the prime

~~~math
 p=12259964326927110866866776219318114192505995223260033679.
~~~

Here $n=184$. Write $\beta^{184}-c=A+B\beta$ and take $y=-A/B\bmod p$. The inverse exists. The multiplier $x=y^{89}$ has order $p-1$. An explicit choice $m=43$, $a=153$, $h=109$ retains $k=29$ of the first $43$ original positions and has $v=20$. The integer inequality $24\cdot2^{109}11^{20}<p$ implies $4V^2<p$, giving $2^{29}$ different sums on that mask. The arithmetic checks can be reproduced in PARI/GP:

~~~gp
b = Mod(t,t^2-t+2);
d = lift(b^184 - (1+2*b));
p = norm(b^184 - (1+2*b))/2;
y = -Mod(polcoef(d,0),p)/polcoef(d,1);
x = y^89;
print([isprime(p), y^184==1+2*y, znorder(x)==p-1]);
J = select(j -> (89*j-153)%184 < 109, [0..42]);
q = apply(j -> floor((89*j-153)/184), J);
print([#J, vecmax(q)-vecmin(q), 24*2^109*11^20 < p]);
~~~

The estimates are pointwise at every prime and stride satisfying the displayed hypotheses. The existence of infinitely many prime divisors of these norms with $L=O(\log p)$ is not established here. For integer dyadic weights an earlier result uses $\mathbb Z[2^{1/J}]$ and one rational folding relation. The two independent complex weights in (1) instead give the rank-two theta series of the actual prime ideal. [Dyadic folding at growing power strides](dyadic-folding-and-binary-subset-sums-at-growing-power-strides.md)
