# Completing the cyclotomic part once at a short prefix

Let $`n=\lceil\log_2p\rceil`$ and $x$ have order at least $n$ modulo the prime $p$. Write $S$ for the natural logarithm of the number of distinct subset sums of $1,x,\ldots,x^{n-1}$ and $R$ for the largest number of positions with distinct subset sums. We give a bound using **one polynomial at one short prefix**. Every later width can use it even if the factors present there have much larger norms.

## The estimate

Use the [regular widths and the common lift](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#the-minimizing-polynomials-on-the-prime-word). On the first $w$ powers let $B(w)$ minimize log covolume plus $v=\ln\sqrt2$ times codimension in the lattice of integer relations. Write $k(w)$ for the codimension at greatest minimizing rank. For a sufficiently large absolute $`C_0`$, suppose $`n\ge2C_0R`$. Otherwise $`S\le2C_0R\ln2`$. Take any regular width $`w_0\in[C_0R,2C_0R)`$, so $`k(w_0)=k(w_0+1)`$. Such a width exists.

At every regular $`w\ge w_0`$ through $n-1$ the minimizing lattice consists of all fitting multiples of $`G_w`$, monic integral of degree $k(w)$ and with unit constant term. We have $`G_w\mid G_{w_0}`$. All these polynomials share an irreducible nontorsion factor $P$ with $P(x)=0\bmod p$.

Choose a primitive integral polynomial $W$ with $P\nmid W$. Require that $W$ be divisible by the entire cyclotomic part of $`G_{w_0}`$, counting multiplicities. Put

~~~math
 Q=\deg W,\qquad
 h=\#\{\text{distinct irreducible factors of }
                   G_{w_0}/\gcd(G_{w_0},W)\}.
~~~

Thus $h\ge1$. Use the normalized circle norm $`\|W\|_r`$, $`0<r\le\infty`$, with $1/\infty=0$.

**Theorem.** Uniformly in these choices,

~~~math
 \boxed{\displaystyle
       S\ll R\ln\left(2+h+\frac QR+\ln\|W\|_r+\frac1r\right).}        \tag{1}
~~~

The expression is defined since $`\|W\|_r\ge M(W)\ge1`$ by Jensen, with $M$ denoting Mahler measure. In particular one may use the constant polynomial one if there is no cyclotomic part.

* If the cyclotomic part divides $`\prod_{i=1}^b(X^{q_i}-1)`$ with positive integers $`q_i`$, take that product. If $h$ is the number of distinct nontorsion factors, then
  $`S\ll R\ln(2+h+b+\sum_i q_i/R)`$.
  There is no bound on the number of divisors of each $`q_i`$.
* If $W$ covers **all factors other than** $P$ to full multiplicity and has degree $O(R)$ with bounded coefficient two-norm, then $S\ll R$, irrespective of the number of factors. More generally, when $R=o(S)$, every polynomial covering those factors and missing $P$ must have $`Q/R+\ln\|W\|_2\ge\exp(c S/R)`$ for some absolute $c>0$, eventually.

The existence of an auxiliary polynomial of uniformly bounded cost in (1) is open.

## A comparison using the gcd

Fix a regular width $`w\ge w_0`$ with $w\ge4Q$. Put

~~~math
       C=\gcd(G_w,W),\quad A=G_w/C,\quad
       c=\deg C,\quad d=\deg A .
~~~

Then $A$ contains $P$, and $`\mathop{\mathrm{lcm}}(G_w,W)=AW`$ up to sign. The gcd includes exactly the copies covered by $W$ at this width. This allows $W$ to contain only some copies of a repeated factor.

For any primitive integral $F$ put $`f_F(m)`$ equal to log covolume of its first $m$ coefficient shifts. The lattice of multiples of degree less than $w$ has log covolume $`f_F(w-\deg F)`$ by Gauss's lemma.

Put $`f=f_{G_w}(w-d-c)`$ and $`J=|\mathop{\mathrm{Res}}(A,W/C)|\ge1`$. Then

~~~math
     f+f_W(w-Q)
       \ \ge\ f_C(w-c)+\ln J+f_{AW}(w-d-Q).                         \tag{2}
~~~

Indeed take the two lattices of fitting multiples of $`G_w`$ and $W$. The product of their covolumes dominates the product for their sum and intersection, by extending a basis of the intersection in each lattice and using orthogonal projection. Their intersection consists of the fitting multiples of $AW$. Their sum has index $J$ in the lattice of fitting multiples of $C$. To see this, divide by $C$ and reduce modulo the monic polynomial $A$. The remainder map has full image $\mathbb Z^d$ and kernel the fitting multiples of $A$. The other summand maps onto the image of multiplication by $W/C$ on $\mathbb Z[X]/(A)$ since $w-Q\ge d$. Its index is the absolute determinant of that multiplication, as claimed.

Use the [singular value comparison (4) and the circle estimate](the-norm-of-the-cyclotomic-part-at-regular-widths.md#a-determinant-comparison-with-the-other-factor-held-fixed) for $AW$ with $W$ in the role of the second factor. This step only concerns coefficient shifts, so it applies also to nonmonic $W$. It gives

~~~math
 f_{AW}(w-d-Q)\ge
   f_W(w-Q)+f_A(w-d-Q)-d\ln\|W\|_r-\frac d r\ln(w/d).
~~~

In detail, multiplication by $W$ on the range of the fitting shifts of $A$ costs at least the product of its smallest $w-d-Q$ singular values. The remaining $d$ singular values have log product at most $`d\ln\|W\|_r+(d/r)\ln(w/d)`$ by embedding in cyclic convolution and averaging the boundary phase.

All fitting shifts of $A$ are a trial at $w$. Thus $`f_A(w-d)\ge f+vc`$. Also $`f_A`$ is concave from zero by translation of the successive orthogonalization problems. Since $f+vc\le B(w)$,

~~~math
           f_A(w-d-Q)\ge f+vc-\frac{Q B(w)}{w-d}.
~~~

After cancellation of $`f_W`$ in (2), we obtain the local inequality

~~~math
  \boxed{\displaystyle
    f_C(w-c)+vc+\ln J
       \le d\ln\|W\|_r+\frac d r\ln(w/d)+\frac{Q B(w)}{w-d}.}         \tag{3}
~~~

No bound on the norm of the gcd itself occurs in (3).

## Summing after one cutoff

Set $z=w/R$, taking $`C_0`$ sufficiently large. The [degree argument at (6)](a-bounded-number-of-nontorsion-factors-at-one-short-prefix.md#a-range-of-widths-with-the-same-distinct-factors) applied at $s=t=w$ to the factors in $A$ gives

~~~math
         d\ll\sqrt h\, R(1+\ln z)^{9/8}z^{-1/8}
            \ll\sqrt h\,R z^{-1/16}.                                \tag{4}
~~~

Indeed $A$ divides $`G_{w_0}/\gcd(G_{w_0},W)`$ by comparing multiplicities, so at most $h$ distinct factors occur, all nontorsion. Each has degree $O(B(w)^{5/4}w^{-1/4})$. The sum of degrees weighted by squared multiplicity is $O(B(w))$. Now apply Cauchy–Schwarz and $B(w)\ll R(1+\ln z)$.

Put $`K=2+h+Q/R+\ln\|W\|_r+1/r`$. We have $d\le2048R$ and
$d\ln(w/d)\ll d\ln z+\sqrt{Rd}$ by the boundedness of $\sqrt u\ln(1/u)$ for $`0<u\le1`$. Drop $`f_C(w-c)\ge0`$ and $\ln J\ge0$ in (3).

Substitution of (4) then gives at every regular width $`w\ge\max(w_0,4Q)`$

~~~math
              k(w)=c+d\ll R K^2 z^{-1/32}.
~~~

Sum $k(w)/w$ from $`w_0`$ through $n-1$. Up to $w=4RK^{64}$ use $k(w)\le2048R$, giving $O(R\ln K)$. Above this cutoff the displayed power bound costs $O(R)$ by integral comparison. There are only $O(R)$ nonregular widths, each contributing at most one, by monotonicity of $k$ and the strict decrease at each such width. Thus

~~~math
                 \sum_{w=w_0}^{n-1}\frac{k(w)}w\ll R\ln K.
~~~

Now $`w_0=O(R)`$, so the [rank comparison (5)](a-triple-logarithm-in-the-number-of-independent-positions.md#a-comparison-over-all-widths-with-one-error-budget) gives $S\le2B(n)\ll R\ln K$, proving (1).
