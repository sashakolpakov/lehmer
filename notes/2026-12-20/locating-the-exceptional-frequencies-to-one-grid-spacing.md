# Locating the exceptional frequencies to one grid spacing

Fix a sufficiently large deletion length $t$, an integer $2\le k\le t^{1/4}$ and an integer $L\ge68$. Use the [bounded Fourier test](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#the-finite-test) at prime period $r$, with $m=r-t$ and $u=(\ln 2)/L$. Allow the list $\xi$ to vary over all permitted choices at each period. Write $Y$ for the readings on the first $m$ sites with digits bounded by $512$ and all interval sums at each listed frequency bounded by $2048k$.

The [complementary determinant estimate (7)](the-actual-deletion-loss-at-fixed-frequencies.md#localization-by-the-complementary-determinant) locates the neutral roots of a polynomial within $O_{t,k}(r^{-1/2})$ of the list. We improve the scale to $O_{t,k}(r^{-1})$ by passing to a divisor. A single neutral root too far from the list lets us cover the contribution of its entire irreducible factor.

## The result

For every sufficiently large prime $r$ in terms of $t,k,L$, if $Y\ne G$ there is a monic integer polynomial $P$ of degree at most $t$ with unit constant term, no cyclotomic factors and $0<\ln M(P)<u$. Every neutral root $\gamma$ of $P$ is simple and satisfies

~~~math
        \boxed{\displaystyle
              \min_\nu|\gamma-\xi_\nu|\le C_{t,k}/r .}                \tag{1}
~~~

There is an isomorphism respecting the actions of $T$ and multiplication by $X$,

~~~math
         G/P(T)G \simeq \mathbb Z[X]/(P,\Phi_r),\qquad
                         a\longmapsto 1,
         \qquad \Phi_r=1+X+\cdots+X^{r-1}.
~~~

Every element of $P(T)G$ has a legal reading. Moreover,

~~~math
      \ln\frac{|G|}{|Y|}
        \le t\ln M(P)+O\left(k^2\ln(2t)+\frac{t^2\ln r}{r}\right).     \tag{2}
~~~

In particular, suppose there is no hyperbolic nontorsion irreducible unit polynomial of degree at most $t$ and log measure below $u$. Then the fraction of permitted lists at which **any** group in the test can fail coverage is $O_{t,k}(1/r)$. Here hyperbolic means that the polynomial has no root of modulus one.

## The real space of residues

Use the width $j$ and polynomial $F$ from the [determinant calculation](the-actual-deletion-loss-at-fixed-frequencies.md#a-complementary-determinant-on-the-deleted-positions) furnished by a failure of coverage. In particular $d=\deg F\le t$, $m-j\le d$, $0<\ln M(F)<u$, and $F$ is monic with unit constant term. The [localization and constant mode arguments](the-actual-deletion-loss-at-fixed-frequencies.md#localization-by-the-complementary-determinant) give $F(1)\ne0$ and simplicity of all neutral roots. These facts hold for lists varying with $r$. There are only finitely many possible $F$ even as $L$ varies, by the degree bound and $M(F)<2^{1/68}$.

Let $F_0$ be $F$ with all cyclotomic factors removed. By [recovery of the whole quotient](the-actual-deletion-loss-at-fixed-frequencies.md#recovering-the-whole-quotient) we have

~~~math
         G/F(T)G=G/F_0(T)G\simeq\mathbb Z[X]/(F_0,\Phi_r).
~~~

For any monic divisor $P$ of $F_0$, taking the quotient on both sides by the image of multiplication by $P$ gives the asserted isomorphism for $P$.

Write

~~~math
       A=\mathbb Z[X]/(F),\qquad A_{\mathbb R}=\mathbb R[X]/(F),
       \qquad R(w)=w/\Phi_r\quad\text{in }A_{\mathbb R}.
~~~

Division is possible since $d<r-1$ and $\Phi_r$ is irreducible over the rationals. Use the Euclidean norm in the power basis and write $[v]$ for the unique polynomial of degree less than $d$ representing $v$. We identify a polynomial supported in $[0,j)$ with its vector padded to length $r$.

With $S$ the cyclic shift, put

~~~math
       B=D(S),\qquad D(z)=(1-(1-1/k)z)
                  \prod_{\nu=1}^{k-1}(1-(1-1/r)\overline{\xi_\nu}z).
~~~

We first show that the image under $R$ of the real words $w$ supported in $[0,j)$ with $`\|B^{-1}w\|_\infty\le 1/2`$ contains a Euclidean ball about zero of radius $\epsilon_{t,k}>0$.

Every entry of $B^{-1}$ is $O_k(1)$. Indeed write $D(z)=\prod_\nu(1-c_\nu z)$. The $c_\nu$ are separated by a positive constant depending only on $k$ by the grid condition, so the coefficients in the partial fraction expansion of $1/D$ in $1/(1-c_\nu z)$ are $O_k(1)$. Each corresponding inverse matrix is

~~~math
         (I-c_\nu S)^{-1}
           =\frac{\sum_{i=0}^{r-1} c_\nu^i S^i}{1-c_\nu^r}
~~~

with entries bounded by $(1-e^{-1})^{-1}$. Given $v\in A_{\mathbb R}$ put $q=v/(X-1)$, possible since $F(1)\ne0$. Take

~~~math
            w=-[q]+X^{j-d}[X^{r-j+d}q].
~~~

This is supported in $[0,j)$ and represents $(X^r-1)q=\Phi_r v$. Since $r-j+d\le3t$, its coefficient one-norm is $`O_t(\|v\|_2)`$ by finiteness of the possible $F$. The entry bound proves the ball assertion.

## A long direction from one neutral root

Let $\gamma$ be a neutral root of $F_0$. It is nonreal. In $A_{\mathbb C}=\mathbb C[X]/(F)$ let $e_\gamma$ be the idempotent equal to one at $\gamma$ and zero modulo $F/(X-\gamma)$. It exists by simplicity. With $N=\lfloor r/2\rfloor$ and $c\in\mathbb C$ put

~~~math
       z=2\mathop{\mathrm{Re}}\left(
          \frac{\Phi_r(\gamma)c}{N D(\gamma)}
           [e_\gamma]\sum_{i=0}^{N-1}\gamma^{-i}X^i\right).
~~~

Here the real part acts coefficient by coefficient. For large $r$ the product $D(X)z$ has degree less than $j$, so it coincides with $Bz$. The sum in the formula evaluates to $N$ at $\gamma$. Consequently

~~~math
       R(Bz)=2\mathop{\mathrm{Re}}(c e_\gamma),\qquad
       \|z\|_\infty
          \ll_{t,k}\frac{|c|}{r|D(\gamma)|}.                          \tag{3}
~~~

The bound uses $|\Phi_r(\gamma)|\le 2/|1-\gamma|$ and the coefficient one-norm of $[e_\gamma]$. As the frequency slots are separated and the first factor of $D$ has modulus at least $1/k$ on the circle,

~~~math
             |D(\gamma)|\gg_k \min_\nu|\gamma-\xi_\nu|.               \tag{4}
~~~

Indeed every slot except a nearest one is a bounded distance away, and the nearest factor is at least $(1-1/r)^{1/2}$ times its distance.

## Covering whole factors on a torus

Choose a product $Q$ of distinct irreducible factors of $F_0$ each having a neutral root, and choose one such root $\gamma_i$ per factor. Each chosen factor occurs only once in $F$. The ideal

~~~math
          E=(F/Q) A_{\mathbb R}
~~~

is the direct summand belonging to these factors. It is a rational subspace, so $\Gamma=E\cap A$ is a full lattice in $E$. The planes $`2\mathop{\mathrm{Re}}(\mathbb C e_{\gamma_i})`$ together have dense image under addition in $E/\Gamma$.

To verify density, any linear functional on $E$ integral on $\Gamma$ restricts to a rational functional on the rational summand. That summand is a product of number fields. On each field the functional is the trace pairing with a field element by nondegeneracy of the trace. If the functional vanishes on the chosen plane, the corresponding embedding of that field element is zero, and hence the element is zero. Thus only the zero character annihilates all the planes. This proves density, for instance by averaging over expanding boxes in the plane parameters. Every nonconstant character has average tending to zero, so by trigonometric approximation the averages converge to Haar probability.

By compactness there exists $K_{t,k}$ such that the sums of these plane vectors with $|c_i|\le K_{t,k}$ form an $\epsilon_{t,k}$-net on the torus. One constant suffices for all possibilities by finiteness. Choose $C_{t,k}$ in (1) so large that if each selected root violates (1), the words in (3) realizing this net together cost at most $1/2$ in the sup norm of $z$. This is possible by (3), (4) and the bound of $t$ on the number of planes.

Now take $Q$ to contain exactly the factors having a neutral root that violates (1), using such a root in each factor. Put $P=F_0/Q$. For every $v\in E$, the net followed by the small ball correction gives a real word $w$ supported in $[0,j)$ with

~~~math
          R(w)-v\in\Gamma,\qquad \|B^{-1}w\|_\infty\le1 .             \tag{5}
~~~

This includes $Q=1$, when $E=0$.

## Returning to integer words

Take $g\in P(T)G$. Since the cyclotomic factors of $F$ act invertibly on $G$, we have $(F/Q)(T)G=P(T)G$. Thus $g$ has a width-$`j`$ integral reading $w_0$ divisible by $F/Q$. Indeed the first $j-d$ positions generate $G$ by the [prefix argument](deleting-one-short-interval-from-a-prime-cycle.md#covering-the-full-cycle). Apply (5) to $v=R(w_0)\in E$. The residue of $w$ modulo $F$ then equals the residue of $w_0+\Phi_r q$ for some $q\in A$. In particular it belongs to $A$.

The integral representative of this residue of degree less than $d$ reads to $g$ modulo $F(T)G$, since $\Phi_r(T)=0$ on $G$. Add a fitting integral multiple of $F$ to correct the reading to $g$, again using the first $j-d$ sites. Call the resulting integral word $w_1$. Then $w_1-w$ is a real multiple of $F$ of degree less than $j$, so $B^{-1}(w_1-w)$ lies in the real span of the minimizing lattice $N_j$. The [section covering bound](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#from-continuous-volume-to-distinct-sums) gives $n\in N_j$ with

~~~math
          \|B^{-1}(w_1-w)-n\|_\infty\le51.
~~~

It follows that $w_1-Bn$ is an integral word reading to $g$ with inverse image under $B$ of sup norm at most $52$. In particular $P=1$ would imply $Y=G$. Thus $P$ has a nontorsion factor, and the asserted properties of $P$ follow.

## Counting the readings

Apply the [volume argument through (10)](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#from-continuous-volume-to-distinct-sums) at width $m$ to $\bar G=G/P(T)G$. Its counted words can be chosen with inverse images of sup norm at most $59$. In that argument two points in the translated set are subtracted. First take the difference of their representatives in the projected space $W$, of sup norm at most $8$. The remaining component of their difference is a single class in the fiber $U/N$, with representative of sup norm at most $51$. This gives the same count. The resulting representatives lie in $B^{-1}\mathbb Z^r$ since their classes belong to the finite subgroup used there.

Each counted word in $\bar G$ gives a whole coset in $G$ by adding the words just constructed. The combined inverse image costs at most $59+52=111$. The [coefficient and interval bounds](arbitrarily-slow-deletions-with-bounded-fourier-sums.md#a-polynomial-that-keeps-every-partial-sum-bounded) give digit bound $4\cdot111<512$ and interval bound $16k\cdot111<2048k$. All these readings belong to $Y$. Thus

~~~math
        \ln\frac{|G|}{|Y|}
             \le \frac{t\ln|\bar G|}{r-1}
                  +O(k^2\ln(2t)+kt/r).
~~~

The resultant formula gives $\ln|\bar G|\le(r-1)\ln M(P)+t\ln r$ by bounding $|\Phi_r(\alpha)|$ at each root $\alpha$ by $r\max(1,|\alpha|)^{r-1}$. This proves (2).

## How many lists can fail

Write $b=\lfloor(k-1)/2\rfloor$ for the number of free slots, one per conjugate pair. There are $\asymp_k r^b$ permitted lists. The upper bound follows by choosing the free slots independently from the grid. For the lower bound take small fixed arcs about their unperturbed positions whose total deviations, including conjugate slots, are less than $1/(10k)$.

Under the stated exclusion of low hyperbolic polynomials, $P$ must contain a nonreal neutral conjugate pair. For large $r$ it cannot use the fixed alternating frequency since the possible roots form a finite set excluding $-1$. Thus some free slot must fall within $C_{t,k}/r$ of a member of that finite set, up to conjugation. For each root this gives $O_{t,k}(1)$ grid choices. If $b\ge1$ the exceptional lists number $O_{t,k}(r^{b-1})$, proving the fraction bound. For $b=0$ there are no exceptions.

More generally, if each nontorsion irreducible unit polynomial of degree at most $t$ and log measure below $u$ has at least $a$ neutral conjugate pairs, the fraction is $O_{t,k}(r^{-a})$, and it is zero for $a>b$. Distinct pairs require different slots for sufficiently large $r$, again by finiteness.
