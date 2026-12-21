# One collision between two binary rows

## A dichotomy at a single prime

Take integers $Q\ge2$, $m\ge1$, a prime $p$ of bit length $2Qm$ and $`x\in\mathbb F_p^\times`$ of order greater than $\sqrt p$. Write

~~~math
 B=\left\{\sum_{j=0}^{m-1} b_j x^{Qj}:b_j\in\{0,1\}\right\},
 \qquad A=\sum_{i=0}^{Q-1} x^i B,\qquad K=\max(2,|B+B|/|B|).
~~~

Thus $A$ consists of all ordinary subset sums on the first $Qm$ positions. Say that two adjacent rows collide if $b+xc=b'+xc'$ for distinct pairs in $B^2$. Distinct binary descriptions of the same element of $B$ do not count.

**Theorem.** For an absolute $C$, suppose

~~~math
                         \ln|B|\ge (2K)^C.                            \tag{1}
~~~

Then exactly one of the following holds.

**No collision.** We have $`|B+xB|=|B|^2`$.
**A collision.** We have

~~~math
          \boxed{\displaystyle
               \ln\frac{|A|}{|B|}\ll \big(\ln(2K)\big)^5 .}           \tag{2}
~~~

In the second case there is a nontorsion algebraic unit $\alpha$ with

~~~math
      \mathbb Q(\alpha)=\mathbb Q(\alpha^Q),\quad
      d=\deg\alpha\le1+\log_2 K,\qquad Q\ln M(\alpha)<0.8.            \tag{3}
~~~

Its minimal polynomial vanishes at $x$ modulo $p$. The **entire partition** of the binary words of length $Qm$ by their value is the same at $\alpha$ and at $x$. The constants are independent of the stride. In particular if $Q$ is greater than an absolute constant times

~~~math
             \left(\frac{\ln(3+\ln K)}
                         {\ln\ln(10+\ln K)}\right)^3 ,
~~~

there is no collision. This follows from (3) and the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), with the bounded degrees handled by coefficient finiteness.

## First lift just the sparse row

Put $y=x^Q$. Then $`|B+yB|\le 2|B+B|`$, since moving the row forward one position within its stride introduces only one additional bit. For every $j\ge1$ the same reasoning gives

~~~math
                         |B+y^j B|\le 2^j K|B|.                       \tag{4}
~~~

Use the [finite dilate theorem (1)–(2)](a-finite-bound-for-all-the-initial-dilates-of-a-set.md#a-bound-with-a-specified-range) at $W=B$, multiplier $y$, $\eta=1/20$ and $J=\lceil 100\ln(2K)\rceil$. The size parameter $R$ there equals $`\ln|B|`$ since $`|B|\le 2^m`$. Condition (1) suffices for the theorem by increasing $C$. The order of $y$ is at least $\sqrt p/Q$, sufficient since $m\ln 2\ge (2K)^C$. We obtain a nonzero nontorsion $\beta$, of degree $`d\le1+\log_2 K`$, with primitive minimal polynomial $f$ vanishing at $y$ modulo $p$. By (4),

~~~math
                H_\beta=\ln M(\beta)
                   \le\frac{\ln2+(\ln K)/J}{1-\eta}<0.8.             \tag{5}
~~~

We allow nonmonic $f$ at this stage.

For every nonzero integer polynomial $g$ of degree $l$, if $g(\beta)\ne0$ then the nonzero integer resultant satisfies

~~~math
 \ln|\mathop{\mathrm{Res}}(f,g)|
                   \le l H_\beta+d\ln\|g\|_1,                       \tag{6}
~~~

by taking the product over the conjugates of $\beta$ and including the leading coefficient of $f$ to power $l$. A common root modulo $p$ forces divisibility by $p$. Since $d=O(\ln(2K))=O(\ln m)$, the bound for a difference of two binary words on this row is strictly less than $\ln p$. Equalities on the row therefore lift to $\beta$. Conversely, if $g(\beta)=0$, Gauss's lemma gives divisibility by $f$ over the integers and hence $g(y)=0$ modulo $p$.

## One collision recovers the missing root

A collision gives integer polynomials $g,h$ of degree less than $m$ with coefficients in $`\{-1,0,1\}`$ such that

~~~math
                    x=g(y)/h(y),\qquad h(y)\ne0 .
~~~

Here $h(\beta)\ne0$ as well. Now $G(Z)=g(Z)^Q-Zh(Z)^Q$ vanishes at $y$ modulo $p$. Its degree is at most $Q(m-1)+1$ and its coefficient norm at most $2m^Q$. If $G(\beta)\ne0$, (6) gives

~~~math
       \ln p\le 0.8Qm+d(\ln2+Q\ln m)
                 < (2Qm-1)\ln2\le\ln p
~~~

for all sufficiently large $m$, uniformly in $Q$. Thus

~~~math
           \alpha=\frac{g(\beta)}{h(\beta)},\qquad
           \alpha^Q=\beta,\qquad \mathbb Q(\alpha)=\mathbb Q(\beta).
~~~

The primitive resultant of $`f_\alpha(Y)`$ and $Z-Y^Q$, where $`f_\alpha`$ is the primitive minimal polynomial of $\alpha$, is $f(Z)$ up to sign. Indeed the degrees are equal, and primitivity follows modulo every prime as in [the proof of (7)](a-finite-bound-for-all-the-initial-dilates-of-a-set.md#the-cost-of-the-last-power). Its product formula gives $`Q\ln M(\alpha)=H_\beta`$. Therefore $`\ln M(\alpha)<0.4<\ln 2`$, forcing $\alpha$ to be an algebraic unit. Clearing the denominator in $`f_\alpha(g(\beta)/h(\beta))=0`$ and reducing gives $`f_\alpha(x)=0\bmod p`$.

For any difference between full binary words nonzero at $\alpha$, its resultant with $`f_\alpha`$ has log magnitude at most

~~~math
                   mH_\beta+d\ln(Qm)<\ln p .
~~~

Thus the full partitions agree as claimed. Only the one collision was needed to pass from the short row to the full word.

## Bounding the cost of adding all rows

We finish in the common number field, writing $A,B$ for the lifted sets. The sizes of $A,B$ agree with the original sizes. The same holds for $B+B$ by (6) applied to differences of words with digits through two. We write $j\cdot B$ for a sum of $j$ copies, and $cB$ for multiplication by a scalar $c$.

For every $`0\le i<Q`$ we can write

~~~math
             a\alpha^i=\sum_{j\lt d} c_{ij}\beta^j,\qquad
             a,c_{ij}\in\mathbb Z,\quad a\ne0,\qquad
             \ln(2+|a|+\max|c_{ij}|)\ll d^2 .                        \tag{7}
~~~

Indeed use the matrix of the powers $1,\beta,\ldots,\beta^{d-1}$ at all embeddings. Its determinant is nonzero. Its square is a rational integer, the discriminant. Take that square for $a$. Cramer's rule gives each $`c_{ij}`$ as the product of the determinant and a determinant with one column replaced by the values of $\alpha^i$. This product is rational and an algebraic integer. Each entry has magnitude at most $e^{0.8d}$ by (5) and $\alpha^Q=\beta$, so the determinant bounds give (7).

Here are the additive estimates used with (7). We have
$`|u\cdot B-v\cdot B|\le K^{u+v}|B|`$ for nonnegative integers $u,v$. For example, choose a nonempty $Y\subseteq B$ minimizing $`|Y+B|/|Y|`$. The [minimal growth inequality](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) gives $`|Y+u\cdot B|\le K^u|Y|`$. Use $-Y$ in Ruzsa's triangle inequality to get the assertion.

For nonzero scalars put $`D(c)=\ln(|B-cB|/|B|)`$. Then $D(cd)\le D(c)+D(d)$ for nonzero $c,d$, by inserting $cB$. Also

~~~math
             D(c+1)\le D(c)+3\ln K\qquad(c\ne0,-1)
~~~

since $B-(c+1)B\subseteq (B-B)-cB$ and we may insert $B$ in the triangle inequality. We have $D(1),D(-1),D(2),D(\beta)\le 3\ln K$ by the preceding estimates, using that $-B$ is a translate of $B$ for the bound at $\beta$. Building any nonzero integer $c$ by its binary expansion, and then using multiplicative subadditivity, gives

~~~math
                D(c\beta^j)\ll (\ln(2+|c|)+j)\ln K .
~~~

In particular each nonzero summand on the right of (7) has this cost $O(d^2\ln K)$. For such a scalar $z$ take a maximal disjoint family of translates of $-B$ by elements of $zB$. There are at most $e^{D(z)}$ of them. Their centers plus $B-B$ cover $zB$.

Now $aA$ is contained in the sum of the $`c_{ij}\beta^j B`$ over all nonzero entries. With $s\le Qd$ such entries, its size is at most

~~~math
        \exp(O(s d^2\ln K))\, |s\cdot B-s\cdot B|
                         \le \exp(O(Qd^3\ln K))|B| .
~~~

The degree estimate after (3) gives $Q=O(d)$, so this proves (2). An input without collisions has $`|A|\ge |B|^2`$, incompatible with (2) by (1) after increasing $C$.

## What the dichotomy leaves open

At each sufficiently large fixed stride, the [one-dilate criterion](one-dilate-of-the-binary-sums-on-a-single-row.md#the-test) asks for divergence of $`|B+xB|/|B|`$ in a specified size range. If this ratio is bounded by $L$, then $`|B+B|\le L^2|B|`$ by Ruzsa's triangle inequality and the symmetry of $B$ up to translation. Thus (1) eventually holds and the second case is forced. Conversely in the second case bounded $K$ already bounds this ratio by (2). The remaining issue is to rule out **bounded doubling together with even one adjacent-row collision** at a fixed stride in that test. The dichotomy alone allows the two to persist.
