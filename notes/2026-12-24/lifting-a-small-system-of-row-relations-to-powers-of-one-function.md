# Lifting a small system of row relations to powers of one function

## One function for every label

Let $\alpha$ be any nontorsion algebraic unit. Let $q$ be prime, $\beta=\alpha^q$ and $b=\ln M(\beta)$. Use a set $A$ of $t$ distinct integers from $[0,q)$ and put $K=\mathbb Q(T)$. Say that a space of rows $U\subseteq K^A$ is admissible if

~~~math
                   \sum_{i\in A} f_i(\beta)\alpha^i=0
               \qquad(f\in U\cap\mathbb Q[T]^A).
~~~

Write $h$ for the circle mean of the log Euclidean norm of the primitive integral tuple of maximal minors of $U$. We write $m(P)$ for log Mahler measure in all variables, and $`P_y`$ for the primitive minimal polynomial in $Z$ of an algebraic function $y$ over $K$.

**Theorem.** Suppose $U$ is admissible and nonzero. Write $W$ for its bilinear annihilator and $d=\dim W$. Then $`1\le d<t`$. Put

~~~math
            s=\lfloor(q-1)^{1/d}\rfloor,\qquad Y=1+h+\ln(d+1).
~~~

Suppose

~~~math
                s\ge4,\qquad b> 8qY/\sqrt{s}.                       \tag{1}
~~~

There is a nonzero algebraic function $w$ over $K$, with no positive power equal to an integral power of $T$, for which

~~~math
 \boxed{\displaystyle
   (T^{j_i}w^{m_i})_{i\in A}\in W\otimes_K\overline K,\qquad
    m(P_w)\le\frac{h}{t-d}.}                                         \tag{2}
~~~

Here the $`j_i`$ are integers and the $`m_i`$ are **distinct** integers. The column in (2) specializes simultaneously to $`(\alpha^{i-i_0})_{i\in A}`$ for some $`i_0\in A`$ in the sense of limits of field embeddings.

Consequently if (1) holds, $h\le u(t-d)$, $u\to0$ and $t$ is at most a fixed power of $1/u$, then eventually

~~~math
                        t\le d(d+1)/2.                               \tag{3}
~~~

Indeed $h(W)=h$ by complementary minors. Apply the [product theorem for algebraic functions](products-of-conjugate-algebraic-functions-and-the-rank-of-a-list-of-powers.md#a-criterion-for-spanning-all-coordinates) to (2). No condition on reciprocity or on the degrees in $T$ is needed.

## Compress the pivots and one extra label

The polynomial modules obtained by intersecting $U$ and $W$ with $\mathbb Q[T]^A$ are saturated. They admit bases of full rank at $\beta$ since their quotients in the ambient module are free over $\mathbb Q[T]$. They specialize to mutually annihilating spaces of complementary dimensions. Thus $`(\alpha^i)_{i\in A}`$ belongs to the specialization of $W$ after scalar extension.

Take a pivot set $D$ of size $d$ with primitive minor $Q$ of $W$ nonzero at $\beta$. Let $\rho(T)$ denote the norm of the primitive tuple of minors of $W$ on the circle. Using the entries on $D$ as free coordinates $`v_l`$, Cramer's rule gives the other entries of a column in $W$ by

~~~math
                   v_i=\sum_{l\in D}P_{il}(T)v_l/Q(T).
~~~

Each $`P_{il}`$ is zero or a signed entry of that same tuple. For $i\in D$ take $`P_{il}=Q\,\mathbf 1_{i=l}`$.

Fix $`i_0\in D`$ and $`i_*\in A\setminus D`$. There is an integer $`1\le k<q`$ such that the signed residues $`r_l`$ of $`k(l-i_0)`$ for $`l\in D\cup\{i_*\}`$ satisfy

~~~math
                  |r_l|\le M,\qquad M=q/s .
~~~

Indeed omit the anchor and put the $s^d+1$ vectors of residues for multipliers $0,\ldots,s^d$ into $s^d$ equal boxes in $[0,q)^d$. Take the difference of two multipliers in the same box. The $`r_l`$ are distinct since $q$ is prime. Let $`1\le a<q`$ be the inverse of $k$ modulo $q$. Write

~~~math
             l-i_0=a r_l+qe_l,\qquad z_0=\alpha^a .
~~~

Form the Laurent polynomials

~~~math
      R_i(T,Z)=\sum_{l\in D}P_{il}(T)T^{e_l} Z^{r_l},\qquad
      G(T,Z)=R_{i_*}(T,Z)-Q(T)T^{e_{i_*}}Z^{r_{i_*}} .
~~~

The column with entries $`R_i/Q`$ lies in $W$ over $K(Z)$ and at $`(\beta,z_0)`$ has entries $`\alpha^{i-i_0}`$. Hence $`G(\beta,z_0)=0`$, but $G$ is nonzero since the last exponent is new. On the two circles $`|G|\le(d+1)\rho`$, so $m(G)\le h+\ln(d+1)$.

Choose an irreducible integral Laurent factor $P$ of $G$ vanishing at $`(\beta,z_0)`$. Every integral factor has nonnegative log measure, so $`m(P)\le Y<b`$. In particular $P$ cannot depend only on $T$ up to a monomial. Shift to minimum $Z$-exponent zero, so its degree $e$ satisfies $`1\le e\le 2M<q`$. Choose a root $z$ over $K$ and embeddings of $E=K(z)$ with $T\to\beta$ and $`z\to z_0`$. This is possible by [continuity of roots near the specialization](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#simultaneous-choices-of-roots) since $P(\beta,Z)$ is not the zero polynomial by primitivity. Thus

~~~math
             c_i=R_i(T,z)/Q(T)\in E^\times,\qquad
             c_i\longrightarrow\alpha^{i-i_0}.                      \tag{4}
~~~

## A separate approximation for each remaining coordinate

For each $i$, put $L=\lfloor\sqrt s\rfloor$ and find integers $\ell,p,\nu$ with

~~~math
         1\le\ell\le L,\qquad |p|\le q/L,\qquad
                     \ell(i-i_0)=ap+q\nu .
~~~

Use the same box argument in one dimension on multiples of $`k(i-i_0)`$. The Laurent polynomial

~~~math
                F=R_i^\ell-Q^\ell T^\nu Z^p
~~~

vanishes at $`(\beta,z_0)`$. We show it vanishes at $(T,z)$ too. Assume $F\ne0$ and shift to minimum $Z$-exponent zero. Its degree $`D_F`$ and circle mean $v(F)$ of the log of the sum of the absolute values of its $Z$-coefficients satisfy

~~~math
   D_F\le 2\max(LM,q/L)\le4q/\sqrt s,\qquad
   v(F)\le \ell h+\ln(d^\ell+1)\le LY.
~~~

The second inequality uses the pointwise bound $d\rho$ for the coefficient sum of $`R_i`$.

The resultant in $Z$ of $P$ and the shifted $F$ vanishes at $\beta$. If nonzero, it is integral Laurent in $T$, so its log measure satisfies

~~~math
        b\le m(\mathop{\mathrm{Res}}_Z(P,F))
              \le D_F m(P)+ e\,v(F)\le 6qY/\sqrt{s}.
~~~

Indeed factor the resultant over the roots $\lambda$ of $P$ and bound $`|F(T,\lambda)|`$ by its coefficient sum times $`\max(1,|\lambda|)^{D_F}`$. The leading coefficient of $P$ occurs to exponent $`D_F`$, giving the displayed inequality by Jensen, including when $`D_F=0`$. This contradicts (1). Irreducibility of $P$ gives $F(T,z)=0$. We have proved, with possibly different integers for every $i$,

~~~math
                       c_i^\ell=T^\nu z^p .                         \tag{5}
~~~

Only $d$ differences had to be approximated at once. The other $t-d-1$ differences incur no further loss in the exponent of $q$.

## Removing torsion and bounding the measure

Take the multiplicative group generated by $T,z$ and all $`c_i`$, modulo the subgroup generated by $T$. By (5) its rank is at most one. To check torsion, suppose a word $y$ in these generators satisfies $y^l=T^j$ for $l>0$. Its limit in (4) is $\alpha^f$ for some integer $f$, hence $lf=qj$. Taking norms to $K$ and orders at $T=0$ gives $l\mid ej$. Therefore $q\mid ef$. Since $`e<q`$ we have $q\mid f$. Now $yT^{-f/q}$ is a root of unity whose images tend to one. Its order is fixed, so it equals one.

The class of $z$ is nontrivial since its limit is $\alpha^a$ with $`0<a<q`$. Thus this group is infinite cyclic. Choose a word $w$ lifting its generator. Writing $`c_i=T^{j_i}w^{m_i}`$ gives distinct $`m_i`$, since equality of two classes would by (4) make the labels congruent modulo $q$. The column belongs to the extension of $W$ by construction. Apply the [iterated last-coordinate bound (4)](the-last-coordinate-of-a-relation-between-row-labels.md#a-bound-for-one-coordinate) on all labels to obtain $`h\ge(t-d)m(P_w)`$, completing (2).
