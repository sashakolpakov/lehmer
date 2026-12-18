# All binary collisions in a Salem field of degree at least eight

Let $K=\mathbb Q(\lambda)$ for a Salem number $\lambda>1$ of degree $2e$, and put $F=\mathbb Q(\lambda+\lambda^{-1})$. Say that $z\in K^\times$ admits a binary collision if two different finite binary words of the same length give the same value at $z$. Equivalently, $z$ is a root of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$. Let $\eta>1$ generate the positive relative norm-one units of $K/F$ at the embedding where $\lambda>1$, and put $\phi=(1+\sqrt5)/2$.

**Theorem.** If $[K:\mathbb Q]\ge8$, the complete list of elements admitting a binary collision is

~~~math
  \{\pm\eta^k:k\in\mathbb Z,\ |k|\ln\eta<\ln2\}
      \ \cup\ \big(\{\pm\phi,\ \pm\phi^{-1}\}\cap F\big).              \tag{1}
~~~

In particular, with $k_0=\lceil\ln2/\ln\eta\rceil-1$, the list has exactly $2+4k_0+4\mathbf1_{\sqrt5\in F}$ members. The theorem allows every signed polynomial degree and word length. The proof also bounds the possible relative norms in the two smaller Salem degrees. A quartic example shows that the list itself can fail there.

## A bound for the product of two roots

Trim the initial zero coefficients of a signed word and multiply by its leading sign. The resulting $W$ is monic with constant coefficient $\pm1$. All roots and their inverses have modulus strictly below two, by leading-term domination for $W$ and its reversal. Thus every root is an algebraic unit. More sharply, if $r_1,r_2$ are any two roots counted with their multiplicities, then

~~~math
        \frac{2}{3\sqrt3}\le |r_1r_2|\le\frac{3\sqrt3}{2}.              \tag{2}
~~~

For $0<R<1$, Jensen's formula and the quadratic mean give

~~~math
 \sum_{W(r)=0}\ln^+(R/|r|)
 =\int_0^{2\pi}\ln|W(Re^{it})|\,\frac{dt}{2\pi}
 \le\frac12\ln\left(\sum_{j\ge0}R^{2j}\right).
~~~

The two chosen terms bound $\ln(R^2/|r_1r_2|)$ from above. Hence $|r_1r_2|\ge R^2\sqrt{1-R^2}$. Take $R^2=2/3$, then apply the same inequality to the reversed word. This proves both sides of (2).

## The relative norm outside the trace field

The nontrivial involution $\iota$ of $K/F$ sends $\lambda$ to $\lambda^{-1}$. Indeed the inverse is a conjugate of the same Salem number, and $\lambda$ solves its quadratic equation over $F$. The field $F$ is totally real. Exactly one of its $e$ real places has two real extensions to $K$; every other place has a complex conjugate pair. At each complex embedding $\sigma$ of $K$, one has $\sigma\iota=\overline\sigma$. These statements follow by applying the embeddings to $\lambda$, whose nonreal conjugates have modulus one. [Smyth, *Seventy years of Salem numbers*, §2](https://arxiv.org/abs/1408.0195)

In fact every $z\in K\setminus F$ generates $K$. Its images under the two real embeddings differ since $\iota z\ne z$, and its image under every complex embedding is nonreal for the same reason. Each real embedding of $\mathbb Q(z)$ therefore has $[K:\mathbb Q(z)]$ real extensions. The two different ones already found account for both real embeddings of $K$. This gives $[K:\mathbb Q(z)]=1$.

Suppose such a $z$ admits a binary collision. Write $u=z\iota z\in\mathcal O_F^\times$ and $w=u+u^{-1}-2$. For every embedding of $F$, $u$ is the product of two distinct roots of the same $W$. Thus $1/C\le|u|\le C$ there, where $C=3\sqrt3/2$. At every positive conjugate of $u$ this gives $0\le w<1$, since $C+C^{-1}=31/(6\sqrt3)<3$. All conjugates of $u$ at the $e-1$ complex pairs of $K$ are positive. If $u$ is positive also at the distinguished place, then $|N_{F/\mathbb Q}(w)|<1$. This integer must vanish, so $u=1$.

If $u$ is negative at the distinguished place, its $w$ lies in $(-5,-4]$. At every other place $|w(w-1)|\le1/4$, and consequently

~~~math
     |N_{F/\mathbb Q}(w(w-1))|<30\cdot 4^{-(e-1)}.
~~~

For $e\ge4$ this is less than one. Neither $w$ nor $w-1$ can vanish at the negative place, a contradiction. This proves $N_{K/F}(z)=1$ in every degree covered by (1).

## Enumerating the collisions and proving their existence

For a norm-one unit all complex conjugates have modulus one and the two real images are reciprocal. The map taking such a unit to the logarithm of its absolute value at the distinguished real embedding has kernel $`\{\pm1\}`$. Only finitely many norm-one units have this logarithm in any fixed bounded interval, since their conjugates and hence their monic minimal-polynomial coefficients are bounded. The image is a discrete subgroup of $\mathbb R$ containing $\ln\lambda>0$. Its smallest positive member is $\ln\eta$ for a unique positive unit $\eta>1$. This proves that the units in question are exactly $\pm\eta^k$. The house bound $|r|<2$ for every conjugate of a signed root gives the exponent restriction in (1).

Conversely, for $z=\pm\eta^k$ satisfying that restriction let $b=\eta^{|k|}<2$. The distinct binary sums of width $n$ are algebraic integers. In the expanding real coordinate they have modulus at most $n b^{n-1}$, and in all other real or complex coordinates their modulus is at most $n$. Distinct sums cannot lie in the same product of coordinate cells of side $1/2$ in real and imaginary parts: all conjugates of their nonzero difference would have modulus below one. Thus there are $O_K((1+n)^{2e} b^{n-1})$ distinct sums. This is below $2^n$ eventually, proving the collision. The argument includes $k=0$ with all coordinates bounded by $n$.

It remains to classify collisions in $F$. For any totally real signed-word root $z$, the algebraic integer $v=z^2+z^{-2}-2$ has every conjugate in $[0,9/4)$. On $[0,9/4]$ one has $|v(v-1)(v-2)|\le45/64$, by the two stationary values $\pm2/(3\sqrt3)$ and the endpoints. The integer norm gives $`v\in\{0,1,2\}`$. The first two values give exactly $\pm1$ and $\pm\phi^{\pm1}$. For $v=2$, $z^2=2\pm\sqrt3$ and $z-z^{-1}=\pm\sqrt2$. The degree-four field $\mathbb Q(z)=\mathbb Q(\sqrt2,\sqrt3)$ has two conjugates of $z$ of moduli $\sqrt{2+\sqrt3}$, violating (2) because $2+\sqrt3>C$. Thus $v=2$ is excluded. The golden-ratio units have signed quadratic equations, and $\pm1$ have signed linear equations. The only elements of $F$ of relative norm one are $\pm1$, since that norm acts by squaring on $F$. This proves (1) and its count.

## The exceptional norm classes in smaller degrees

The same argument gives at most three distinct relative norm classes outside $F$ in every Salem degree. To see this it remains to consider the negative distinguished norm with $e=2,3$.

For $e=2$ the two conjugates of $u$ have opposite signs and their product is $-1$. Its integer trace $s$ therefore has $|s|\le C-C^{-1}<3$. Trace zero would give $u^2=1$, which has the same sign at both places. The choices $s=\pm1$ give the field $\mathbb Q(\sqrt5)$, and $s=\pm2$ give $\mathbb Q(\sqrt2)$, by the quadratic equation $u^2-su-1=0$. For any one quadratic trace field there are at most two exceptional $u$: its value at the distinguished embedding is the unique negative root for each allowed $s$.

For $e=3$, write the conjugates of $w$ as $-A,b,c$. Then $4\le A<5$ and $0<b,c<1$; equality with zero or one at any place would force that rational value at every place. The norm bound above is now strictly less than $30/16<2$. Hence $w$ and $w-1$ are both units. It follows that $bc=1/A$, $(1-b)(1-c)=1/(A+1)$, and $b+c=1+1/(A(A+1))$. The integer trace $-A+b+c$ lies strictly between $-4$ and $-2$, so it is $-3$. Substitution gives $-A(b+c)+bc=-4$. Thus $w$ is the unique negative root at the distinguished place of

~~~math
                 T^3+3T^2-4T+1.
~~~

This cubic is irreducible by the rational-root test, so it also determines the trace field. For this fixed embedding there is at most one such $w$, leaving at most two possibilities for $u$ by $u+u^{-1}=w+2$. Together with the norm-one class this yields the stated bound. The count here is an upper bound on the possible classes.

In degree four an extra class does occur. Take $z=\sqrt\phi>0$; its word $T^4-T^2-1$ gives a collision. The negative conjugate of $\phi$ shows that it is not a square in $F=\mathbb Q(\sqrt5)$, and $K=F(z)$ has two real places and a complex conjugate pair. Its involution sends $z$ to $-z$, so its relative norm is $-\phi$. To see directly that $K$ is a Salem field, take $\lambda=(z+1)/(z-1)>1$. Both $z+1$ and $z-1$ are units, since their relative norms are $1-\phi$. The map $z\mapsto-z$ sends $\lambda$ to its inverse, and the images of $z$ at its complex embeddings are purely imaginary, giving $|\lambda|=1$ there. Finally $z=(\lambda+1)/(\lambda-1)$, so $\lambda$ is a quartic Salem generator of $K$. This shows why the relative norm restriction requires a degree hypothesis.
