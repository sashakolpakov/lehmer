# Removing prime twists at the first drop

For an algebraic unit $z$ write

~~~math
      A_n(z)=\sum_{i=0}^{n-1}\{0,z^i\},\qquad
      S_n(z)=\ln|A_n(z)|,\qquad H(z)=\ln M(z).
~~~

Fix $`0<h\le(\ln2)/68`$. Suppose $j$ is the **least** positive integer at which some nontorsion algebraic unit $\alpha$ satisfies $`S_j(\alpha)<hj`$. Call such an $\alpha$ a witness. One can take $h=\ln(3/2)/L$ as in the [first drop formula](two-prime-indices-force-exact-products-of-ordinary-binary-sums.md#locating-the-first-drop-exactly). The arguments here work also when earlier lengths allow equality.

A witness of least $`S_j`$ exists because the count is an integer. We prove the following restrictions.

* At **every** witness the minimal polynomial cannot be a polynomial in $X^p$ for any prime $p$. If $K=\mathbb Q(\alpha^p)$ and $[\mathbb Q(\alpha):K]=p-1>1$, there is a witness $b$ generating $K$ with **strictly smaller** $`S_j`$.
* Thus at a least-count witness every prime index $p$ that lowers the field degree must have relative degree a proper divisor $`f_p>1`$ of $p-1$. In particular $p\ge5$. All such twists can be removed simultaneously to give a unit of degree at most $d/F$ and log measure at most $H(\alpha)/F$, where $d=\deg\alpha$ and $`F=\prod_p f_p`$ over these primes.
* If $F>1$, the first drop forces

~~~math
        \boxed{\displaystyle
         \ln d\ \ge\ (2-o(1))\left(F-\frac{H(\alpha)}{h}\right)
                         \frac{jh}{d}
             \ \ge\ \left(\frac{8}{3\sqrt[3]{24}}-o(1)\right)
                         (F-1)h^{-1/3}\ln(1/h)}
                        \qquad(h\longrightarrow0).                    \tag{1}
~~~

The lower bound grows linearly in $F-1$. The full relative degree $p-1$ comparison gives a strict descent of the binary count. The simultaneous removal for the remaining degrees gives an auxiliary unit, with no claim that it too witnesses the drop.

## Comparing sumsets before and after a twist

Let $p$ be an odd prime, $\zeta$ a primitive $`p`$th root of unity, and $K$ a number field over which $\zeta$ has degree $p-1$. Let $`B_0,\ldots,B_{p-1}`$ be finite nonempty subsets of $K$, each symmetric up to translation, meaning $`-B_i`$ is a translate of $`B_i`$. Write

~~~math
      Y=\sum_{i=0}^{p-1}\zeta^i B_i,\qquad
      X=\sum_{i=0}^{p-1}B_i,\qquad T=\prod_{i=0}^{p-1}|B_i|.
~~~

For every nonempty set $E$ of even size in the index set,

~~~math
   \boxed{\displaystyle
       |Y|\ge \left|\sum_{i\in E} B_i\right|
                          \prod_{i\notin E}|B_i|\ge |X|.}              \tag{2}
~~~

Indeed two tuples with the same reading in $Y$ differ by a common shift in every coordinate. Their difference polynomial has degree at most $p-1$ and is a multiple of $1+Z+\cdots+Z^{p-1}$ over $K$. Hence a signed sum on $E$ with equal numbers of plus and minus signs is determined by the reading. Its number of possible values is the first factor on the right by symmetry. Fix one tuple on $E$ for each value and vary every remaining coordinate freely. Within that choice the common shift must vanish, giving the product bound. The other inequality follows by addition.

In particular,

~~~math
                    |X|\lt T\quad\Longrightarrow\quad |Y|>|X|.          \tag{3}
~~~

For if equality held between $`|Y|`$ and $`|X|`$, the last inequality in (2) would be an equality for every pair $E$. Thus in any collision at $X$ all entries outside that pair would be identical. Every index is outside some pair since $p\ge3$, forcing all entries identical.

There is a quantitative comparison. Put $`D_X=\ln(T/|X|)`$ and $`D_Y=\ln(T/|Y|)`$. By (2), the log loss in adding any pair is at least $`D_Y`$. Taking $(p-1)/2$ disjoint pairs and then adding the resulting sets and the singleton gives

~~~math
                         D_X\ge\frac{p-1}{2} D_Y.                   \tag{4}
~~~

The pair argument in (3) works even at $p=3$, where (4) alone gives no strict improvement.

## Prime indices of the field

Write $`K_0=\mathbb Q(\alpha)`$, $`K_p=\mathbb Q(\alpha^p)`$ and $`f_p=[K_0:K_p]`$. A witness has

~~~math
                        d\le j/40,\qquad 0\lt H(\alpha)\lt h .             \tag{5}
~~~

Indeed reduce at arbitrarily large completely split primes with order at least $j$. One may omit prime divisors of the nonzero norms of $\alpha^i-1$ for $`1\le i<j`$. The [ordinary inverse theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) supplies a nontorsion polynomial at each prime with these degree and measure bounds. There are only finitely many such polynomials by the elementary symmetric coefficient bounds. A recurring one must be the minimal polynomial of $\alpha$, since their resultant vanishes modulo infinitely many primes.

Group the $j$ positions by their residue $s$ modulo $p$, writing $`m_s`$ for the number of positions in that row. If $`f_p=p`$, independence of $1,\alpha,\ldots,\alpha^{p-1}$ over $`K_p`$ gives

~~~math
                   S_j(\alpha)=\sum_s S_{m_s}(\alpha^p)
                                    \ge \sum_s h m_s=hj ,
~~~

a contradiction since $j\ge2$ and all $`m_s<j`$. This also excludes a minimal polynomial in $X^p$, which gives that full degree by irreducibility.

Suppose $`1<f_p<p`$. The relative norm $v$ of $\alpha$ satisfies $`v^p=(\alpha^p)^{f_p}`$. Since $p$ is prime, Bézout gives a $`p`$th root $`b\in K_p`$ of $\alpha^p$. It is a nontorsion unit generating $`K_p`$. Thus $\alpha=\zeta b$ for a primitive $`p`$th root of unity $`\zeta\in K_0`$. In particular $`f_p`$ divides $p-1$.

If $`f_p=p-1`$, use (2) with

~~~math
                      B_s=b^s A_{m_s}(\alpha^p).
~~~

Then $`Y=A_j(\alpha)`$, $`X=A_j(b)`$, and $T\ge e^{hj}$ by the shorter-length bound. Consequently $`|X|\le|Y|<T`$ and (3) gives $`S_j(b)<S_j(\alpha)`$. More precisely, writing $\Delta=\ln T-hj\ge0$ and $`\eta=hj-S_j(\alpha)>0`$, (4) gives

~~~math
                    hj-S_j(b)\ge \frac{p-1}2\eta
                                      +\frac{p-3}2\Delta .
~~~

This proves the strict descent. It applies to any witness, including one of least degree instead of least count. At either kind of minimum the case $`f_p=p-1>1`$ is impossible.

## Removing all remaining prime twists simultaneously

Let $\mathcal P$ be the set of primes with $`f_p>1`$. It is finite because the group $\mu$ of roots of unity in $`K_0`$ contains a primitive $`p`$th root for each such prime. In particular $`\prod_{p\in\mathcal P}(p-1)`$ divides $d$, by the degree of the cyclotomic field of conductor $`\prod_{p\in\mathcal P}p`$. For each $p$ fix a representation $`\alpha=\zeta_p b_p`$ as above.

The group of automorphisms $\sigma$ of $`K_0`$ with $\sigma(\alpha)/\alpha\in\mu$ acts **faithfully** on $\mu$. If a nonidentity element fixed $\mu$ pointwise, write $\sigma(\alpha)=\xi\alpha$ where $\xi$ has order $m>1$. For any prime $p\mid m$, the power $\sigma^{m/p}$ multiplies $\alpha$ by a primitive $`p`$th root and fixes $\alpha^p$. Its order is $p$ since $\alpha$ generates $`K_0`$, contradicting $`f_p<p`$. This proves faithfulness. The group is therefore abelian, as $\mu$ is cyclic.

Each extension $`K_0/K_p`$ for $p\in\mathcal P$ is Galois since it is generated by $`\zeta_p`$. Its group $`G_p`$ is contained in the preceding abelian group. The product map from the groups $`G_p`$ into that group is injective. Indeed $`\sigma_p\in G_p`$ multiplies $\alpha$ by a $`p`$th root of unity $`\xi_p`$. In a composition with one factor per prime, these roots get changed by automorphisms but remain roots of the same respective orders. Their product is one only if every $`\xi_p=1`$, by coprimality. Then all $`\sigma_p`$ are the identity.

For distinct $p,q\in\mathcal P$ and $`\sigma_p\in G_p`$, $`\sigma_q\in G_q`$, commutativity on $\alpha$ gives

~~~math
              \frac{\sigma_p(\xi_q)}{\xi_q}
                       =\frac{\sigma_q(\xi_p)}{\xi_p}.
~~~

The two sides are respectively $`q`$th and $`p`$th roots of unity, so both are one. Choosing a nonidentity $`\sigma_q`$ shows that $`G_p`$ fixes every $`q`$th root of unity. Thus

~~~math
                       \theta=\alpha\prod_{p\in\mathcal P}\zeta_p^{-1}
~~~

is fixed by every $`G_p`$, using $`b_p\in K_p`$ at its own prime. The subgroup they generate has order $`F=\prod_{p\in\mathcal P} f_p`$. The fixed field has degree $d/F$ over $\mathbb Q$. Consequently

~~~math
               \deg\theta\le d/F,\qquad H(\theta)\le H(\alpha)/F.   \tag{6}
~~~

The measure comparison follows by summing the positive log radii over all embeddings of $`K_0`$. Their values are unchanged by the twist and every embedding of the smaller field is repeated $`[K_0:\mathbb Q(\theta)]`$ times. In particular if $H(\alpha)$ is less than twice the least positive log measure through degree $d$, then $\mathcal P$ is empty.

## The price of a nontrivial product of degrees

Suppose $F\ge2$. Put $m=j-1$, $e=\deg\theta$, $R=j/d$ and $x=H(\alpha)/h$. The bound at the shorter width and (6) give

~~~math
    \left(F-x\right)\frac{mh}{d}
       \le \frac12\ln d+\ln R+\frac12\ln F+1+\ln2 .                  \tag{7}
~~~

Here are details of the upper bound. In the power basis of $\mathbb Z[\theta]$, let $Z$ be the sum of the real segments $[0,\theta^i]$ for $`0\le i<m`$. As $m\ge e$, translating the unit cube by all distinct binary readings gives sets with disjoint interiors contained in $2Z$. The volume of $Z$ is the sum of absolute maximal minors of the power columns. For example this identity follows by successively adding segments, since the volume added by a segment is its length times the volume of the projection onto its perpendicular space. Each minor has magnitude at most $\exp(\tfrac12 e\ln e+mH(\theta))$. Indeed evaluating at all conjugates multiplies the determinant by the absolute Vandermonde determinant, at least one, and the row norms are at most $`\sqrt e\max(1,|z|)^m`$ at a conjugate $z$. It follows that

~~~math
       mh\le S_m(\theta)\le
          mH(\theta)+e\left(\tfrac12\ln e+\ln(m/e)+1+\ln2\right).
~~~

The last term increases with $e\le m$. Substitute $d/F$ for $e$ and use (6) to obtain (7).

Finally $R>(\ln2)/h$ since the first $d$ powers are independent. By the [fourth root bound (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md), as $h\to0$,

~~~math
       Rh>\frac{S_j(\alpha)}d
          \ge 24^{-1/4} R^{1/4}
                         (\ln R+\ln\ln R-O(1))^{3/4}.
~~~

Rearranging gives $Rh\ge 24^{-1/3}h^{-1/3}(\ln R+\ln\ln R-O(1))$. In particular $\ln R\ge(4/3-o(1))\ln(1/h)$. Also $\ln R=o(Rh)$ and $\ln F=O(F-1)$, so all terms after $\tfrac12\ln d$ in (7) are $o((F-x)Rh)$ uniformly. This proves (1).

These restrictions leave open a first drop at a unit preserving degree under every map $\alpha\mapsto\alpha^p$ with $p$ prime. They also leave open the proper nontrivial subgroups of the cyclotomic Galois groups subject to (1).
