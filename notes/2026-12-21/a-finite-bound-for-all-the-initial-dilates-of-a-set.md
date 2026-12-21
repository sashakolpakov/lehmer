# One algebraic number controls many dilates at a finite prime

## A bound with a specified range

Let $p$ be prime, $`x\in\mathbb F_p^\times`$, $`\varnothing\ne W\subset\mathbb F_p`$, and put

~~~math
 n=|W|,\quad K=\max(2,|W+W|/n),\quad A=|W+xW|/n,\quad
 R=\ln\min(n,p/n).
~~~

**Theorem.** There is an absolute $C$ with the following property. Take an integer $J\ge1$, a real $`0<\eta\le1/2`$ and suppose

~~~math
           R\ge (2K)^{C\ln(2/\eta)} J\ln(2A),\qquad
           \mathop{\mathrm{ord}}_p(x)>2(1+\log_2 K)^2 .              \tag{1}
~~~

There is one nonzero nontorsion algebraic number $\alpha$ of degree at most $`1+\log_2 K`$ whose primitive irreducible polynomial vanishes at $x$ modulo $p$. Write $H=\ln M(\alpha)$, including the leading coefficient. For **both** signs, **all** $1\le r\le J$ and **all** $V\subseteq W$ with $`|V|\ge n(2AK)^{-J}`$,

~~~math
        \boxed{\displaystyle
        \ln\frac{|V\pm x^r V|}{|V|}\ge(1-\eta)rH .}                  \tag{2}
~~~

In particular with $K,A$ bounded and $\eta$ fixed, the available length is proportional to $R$. There is no passage to a subsequence. The [limiting overlap estimate](additive-doubling-and-one-almost-invariant-set.md#a-pointwise-overlap-estimate-at-every-fixed-lag) keeps a further term from the conjugates when the doubling constant and the lag are fixed.

We first retain only the long directions of a progression. We then represent every needed power of $x$ by a rational matrix separately, before showing these matrices multiply correctly. This prevents the cost of lifting a high power from growing with the size of an unreduced matrix product.

## A progression with long sides and unique coordinates

Fix an absolute constant $B=10^6$ and then a sufficiently large absolute $`C_0`$. Start with

~~~math
          F_0=(2K)^{C_0}+100J\ln(2AK).
~~~

We claim that for some $`F\ge F_0`$ there are a set $X$ and a symmetric progression $P$ such that

~~~math
 \begin{gathered}
  W\subset X+P,\qquad |X|\le e^F,\qquad
  P=\pi(\mathcal B\cap\mathbb Z^D),\qquad
  \pi(z)=\sum_{i=1}^D z_i v_i\pmod p,\qquad
  \mathcal B=\prod_{i=1}^D[-N_i,N_i],
  \\ 1\le D\le 1+\log_2 K,\qquad
  \prod_i(2N_i+1)\le e^F n,\qquad t=e^{BF/\eta},
  \\ N_i\ge t,\qquad
       \pi\text{ injective on }t\mathcal B\cap\mathbb Z^D,\qquad
             10\ln t\lt R .                                             \tag{3}
 \end{gathered}
~~~

The $`N_i`$ are integers. We can require $D\ln(2D)\le F/100$.

First [Green and Ruzsa, Theorem 1.2](https://arxiv.org/pdf/math/0403338#page=2) puts $W$ after an affine change of coordinates in an integer interval of length less than $p/4$. Indeed $\ln(p/n)\ge R$ is larger than a sufficiently large fixed power of $2K$ in (1), so their diameter estimate gives this containment. The doubling constant is preserved. Apply [Green and Tao, Theorem 1.7](https://arxiv.org/pdf/math/0511069#page=3) with parameter one. We get at most $\exp(O(K^3\ln^3(2K)))$ translates of a progression of dimension at most $`1+\log_2 K`$ and product of side cardinalities at most $n$. Return to $`\mathbb F_p`$, absorb the translation into $X$ and symmetrize the intervals at cost at most $3$ per direction. Discard directions of length one. This gives the covering and size requirements with $`F=F_0`$.

At each step put $t=e^{BF/\eta}$. If a half-length is less than $t$, move this coordinate into $X$. Otherwise if injectivity fails there is a nonzero integral relation $z\in 2t\mathcal B$ among the steps. Its coordinates have magnitude below $p$, since $`10\ln t<R`$ and each $`N_i\le e^F n`$. Dividing by the gcd gives a primitive relation, still denoted by $z$.

Project along $z$ to the quotient of $\mathbb R^D$ by its span. Write $\rho$ for this projection and $\Gamma=\rho(\mathbb Z^D)$, a lattice by primitivity. The map to $`\mathbb F_p`$ factors on this lattice. We have

~~~math
        |\Gamma\cap\rho(\mathcal B)|
                    \le 2t\, 3^D\prod_i(2N_i+1).                   \tag{4}
~~~

Indeed choose $i$ maximizing $`|z_i|/N_i`$. A projected point comes from an integer vector $u$ with $u-a z\in\mathcal B$ for some real $a$. Subtract an integer multiple of $z$ to arrange $`|a|\le1/2`$. Then $`|u_i|\le N_i+|z_i|/2\le(1+t)N_i`$. For each fixed $`u_i`$, the possible $a$ lie in an interval of length at most $`2N_i/|z_i|`$. Hence the possible $`u_j`$ for $j\ne i$ lie in intervals of length at most $`4N_j`$. Counting gives (4).

Apply [Tao and Vu, Theorem 1.6](https://arxiv.org/pdf/math/0701005#page=3) to the projected body and lattice. Its lattice points are contained in an infinitely proper progression of rank at most $D-1$ with cardinality at most $\exp(O(D^2\ln(2D)))$ times (4). This follows by taking the outer dilation in that theorem and counting the enlarged parameter intervals. Map its steps into $`\mathbb F_p`$, retaining the bound on the product of the side cardinalities even if images coincide. The zero-dimensional case uses the singleton.

In either operation the new rank is smaller and replacing $F$ by $(3B/\eta)F$ covers the cost. There are at most $`1+\log_2 K`$ operations. Consequently (1), with $C$ sufficiently large, guarantees $`10BF/\eta<R`$ throughout, as used above. Rank zero is impossible since $`e^F<n`$. This proves (3).

## Matrices with one denominator

Use (3), let $L=\lceil e^{1000F/\eta}\rceil$, and let $`y\in\mathbb F_p^\times`$ satisfy

~~~math
                          |P+yP|\le L |P| .                           \tag{5}
~~~

Write $`N=\mathop{\mathrm{diag}}(N_1,\dots,N_D)`$ and use the operator norm for the maximum coordinate norm after scaling by $N$. Extend $\pi$ to rational vectors with denominators prime to $p$ by reduction.

There is a rational matrix $`T_y`$ satisfying

~~~math
        \pi T_y=y\pi,\qquad
        \|N^{-1}T_yN\|_\infty\le4L,\qquad
        q(T_y)\le L^2,                                               \tag{6}
~~~

where $q$ is the least common positive denominator of all entries. Moreover $`T_yT_{y'}=T_{yy'}`$ whenever all three satisfy (5).

For integral $z\in L^{-1}\mathcal B$ the $L+1$ translates $i y\pi(z)+P$, $0\le i\le L$, lie in $P+yP$. Two intersect. Thus for some integer $1\le a\le L$,

~~~math
             ay\pi(z)=\pi(w),\qquad w\in 2\mathcal B\cap\mathbb Z^D.
~~~

The vector $w/a$ is unique. Clear two denominators and apply injectivity in (3). It is additive on triples $z,z',z+z'$ in this smaller box by clearing three denominators, since $`6L^2<t`$. The smaller box contains the coordinate vectors. Adding them one at a time, with signs, gives a rational matrix $`T_y`$ on this whole box. Its image there lies in $2\mathcal B$. By convexity this holds on the full real box with half-lengths $`\lfloor N_i/L\rfloor\ge N_i/(2L)`$, proving the norm bound.

For the common denominator put $`Q=q(T_y)`$. Choose $z$ uniformly from $`\{0,1\}^D`$. For each prime $\ell\mid Q$ the integral matrix $`QT_y`$ has a column nonzero modulo $\ell$. Toggling the corresponding bit gives $`\Pr(QT_y z\ne0\bmod\ell)\ge1/2`$. On this event the denominator of $`T_yz`$ retains the entire $\ell$-part of $Q$. Thus its expected log denominator is at least $(\ln Q)/2$, while every such denominator is at most $L$. This proves (6).

For the product, the two matrices $`T_y T_{y'}`$ and $`T_{yy'}`$ agree after applying $\pi$. Multiply their difference by the product of the three denominators, at most $L^6$. Each resulting column lies in $t\mathcal B$ by the norm bounds and $t>100L^8$. Injectivity proves the equality over $\mathbb Q$.

## The cost of the last power

Suppose $x,x^2,\ldots,x^s$ all satisfy (5). Thus $`T_{x^i}=T^i`$ for $`T=T_x`$. The row of steps is a nonzero left eigenvector modulo $p$ with eigenvalue $x$, so the primitive integral associate of $\det(ZI-T)$ vanishes at $x$ modulo $p$. Its leading coefficient is prime to $p$ by (6). Choose a primitive irreducible factor $f$ vanishing at $x$, with positive leading coefficient $a$ and roots $`\alpha_i`$. This choice depends only on $`T_x`$. It cannot be $Z$ or a cyclotomic polynomial. A cyclotomic factor of index $l$ would imply $`\mathop{\mathrm{ord}}_p(x)\le l\le 2\varphi(l)^2\le2D^2`$ by the elementary prime factor formula for $\varphi$. This contradicts (1). Let $\alpha$ be any root of $f$ and put $`H=\ln a+\sum_i\ln\max(1,|\alpha_i|)`$.

We claim

~~~math
         \ln\frac{|P+x^s P|}{|P|}\ge sH-D\ln 6.                      \tag{7}
~~~

Write $U=T^s$, $U'=N^{-1}UN$, $q=q(U)$ and

~~~math
      \Lambda=\{z\in\mathbb Z^D:Uz\in\mathbb Z^D\},\qquad
                          I=[\mathbb Z^D:\Lambda].
~~~

For a basis matrix $E$ of $\Lambda$, the polynomial $`I\det(ZI_D-U)=\pm\det(ZE-UE)`$ is integral, with $`I_D`$ the identity matrix. It is divisible over $\mathbb Q$ by

~~~math
       \mathop{\mathrm{Res}}_Y(f(Y),Z-Y^s)
                  =a^s\prod_i (Z-\alpha_i^s).
~~~

Multiplicities are retained by the characteristic polynomial of the power. This resultant is primitive. Modulo each prime the polynomial $f$ stays nonzero, and the product of its values at all roots of $Y^s-Z$ over the rational function field stays nonzero since none of these roots is algebraic over the constant field. This product agrees up to sign with the reduction of the resultant, even if the degree of $f$ drops. Gauss's lemma now gives $a^s\mid I$.

For a fixed sum in $P+x^s P$, compare all its representations to one of them. The differences in the second input coordinates lie in

~~~math
                \Lambda\cap 2\mathcal B\cap U^{-1}(2\mathcal B).
~~~

Indeed after clearing $q$ the equality of the two sums becomes a zero relation inside $t\mathcal B$ by (6), hence an exact vector identity. The second coordinate difference determines the first.

A fundamental domain for $\Lambda$ lies in $[0,q)^D$, since $\Lambda$ contains $q\mathbb Z^D$ and one can take unit cubes at representatives in that box. Adding this domain to each such lattice point stays inside $3\mathcal B\cap U^{-1}(3\mathcal B)$ by (3) and (6). Let $M$ be the largest absolute square minor of $U'$, including the empty minor. This intersection has volume at most $`6^D\prod_i N_i/M`$. In scaled coordinates use the rows of $U'$ realizing the minor, and the original coordinates outside its column set. The resulting map has absolute determinant $M$ and image in $[-3,3]^D$.

The spectral radius of each exterior power of $U'$ is at most $2^D M$ by its row sums. Taking the power of order equal to the number of eigenvalues of modulus greater than one shows

~~~math
                 2^D M\ge\prod_i\max(1,|\alpha_i|^s).
~~~

The representation count is therefore at most
$`6^D\prod_i N_i/(I M)\le 6^D |P| e^{-sH}`$, using $`|P|\ge 2^D\prod_i N_i`$. Divide $`|P|^2`$ by this bound to get (7).

## Repeating one sum without repeating the covering cost

For equal-size sets $Y,Z$ put $`\delta(Y,Z)=\ln(|Y-Z|/|Y|)`$. Ruzsa's triangle inequality gives the triangle inequality for $\delta$. It is invariant under scaling both sets by a common nonzero scalar.

We have $\delta(W,xW)\le\ln(AK)$ by inserting $-W$. Also $\delta(W,W)\le2\ln K$ by the same insertion. Thus, for $0\le b\le J$ and either sign,

~~~math
          \ln(|W\pm x^b W|/n)\le (b+3)\ln(2AK)\le F/20              \tag{8}
~~~

by iteration and a possible final sign change. Fix an eligible $V$ and write $`v=|V|`$. Shrinking both inputs to $V$ costs at most $\ln(n/v)\le F/100$ on the right of (8).

Fix $r\le J$, $r\ge1$, and $`\sigma\in\{1,-1\}`$. Write

~~~math
    l=\delta(V,\sigma x^r V),\qquad
    k=\left\lceil\frac{100F}{\eta l}\right\rceil,\qquad s=kr .
~~~

Here $`0<l\le F/10`$. Indeed $`1<v<p`$ and a sum of two sets of size $v$ has size greater than $v$ in the prime group, since otherwise two distinct translates would agree. For $1\le j\le s$ write $j=ir+b$ with $`0\le b<r`$. Apply the triangle inequality along the first $i$ successive powers of $\sigma x^r$ and then use (8) at $b$, with the required sign. This gives

~~~math
                 \delta(V,x^j V)\le i l+F/10.
~~~

To pass to $P$, use $`|P-V|\le |X||P-P|\le e^F 2^D|P|`$ and $`e^{-F}n\le|P|\le e^F n`$. Two applications of Ruzsa's triangle inequality, with $V$ and $x^j V$ in the middle, give

~~~math
 \begin{aligned}
  \ln\frac{|P+x^j P|}{|P|}
   &=\ln\frac{|P-x^j P|}{|P|}
   \\ &\le \delta(V,x^j V)+\ln\frac{|P-V|^2}{|P|v}
   \\ &\le k l+6F\le 110 F/\eta .
 \end{aligned}                                                       \tag{9}
~~~

Thus all the intermediate dilates satisfy (5). In particular $`T_x`$ and the factor $f$ above are common to every choice of $V,r,\sigma$ by the construction and uniqueness in (6). Combining (7) and (9) gives

~~~math
         krH\le k l+6F+D\ln6\le k l(1+\eta).
~~~

This implies (2). The translations in (3) cost $O(F)$ only at the ends of the chain. Paying for them at each step would prevent (2).

See [the finite Abel estimate and its consequences](an-abel-average-and-doubling-at-a-specified-prime.md) for the ranges obtained by taking $J$ to grow with $p$.
