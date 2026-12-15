# Substitutions and stable degrees of minimizing binary determinants

At width $`m\ge4`$, take the noncyclotomic irreducible integer factors of nonzero signed binary differences of degree at most $`\lfloor m/2\rfloor`$, removing powers of $`X`$ and normalizing to monic. For a polynomial $`P`$ of degree $`d`$, let $`K_m(P)`$ be the Gram determinant of the coefficient vectors of $`P,XP,\ldots,X^{m-d-1}P`$, with $`K_d(P)=1`$. Let $`C_m`$ be the least determinant on this list, $`b_m=(\ln C_m)/m`$, and $`B=100000`$.

For every $`m\ge B`$, **every minimizing polynomial has exponent gcd one**. If a minimizer has a real root, the ratio of any two distinct roots has infinite order. For all signatures, the degree entering the dyadic tail estimate can be replaced by the *stable degree*, the least degree of a positive integer power of a root. The distinction matters for conjugate roots differing by roots of unity.

## Excluding all proper power substitutions at once

We use three determinant facts. For $`m\ge B`$ the same minimum is obtained over all nontorsion monic irreducible unit polynomials of degree at most $`m/2`$, and $`b_m<0.326`$. For every such unit polynomial $`P`$, the linear interpolation $`f(u)`$ of $`\ln K_j(P)`$ for integers $`j\ge d`$ is concave, and $`f(2d)\ge d\ln2`$. Finally, for any nontorsion unit of degree $`s`$ and log measure $`H`$, at every $`n\ge B`$ one has $`b_n\le2H+s\ln(n)/n`$. [Determinant, concavity and two-width estimates](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md)

Suppose $`Q(X)=P(X^q)`$ with $`q\ge2`$ is a minimizer. The monic polynomial $`P`$ is irreducible and defines a nontorsion unit. The shift Gram matrix for $`Q`$ splits into $`q`$ blocks according to the residues of the shift indices modulo $`q`$, since distinct residues have disjoint supports. At width $`m=qa+r`$, $`0\le r<q`$, there are $`r`$ blocks of $`a+1-d`$ shifts and $`q-r`$ blocks of $`a-d`$ shifts of $`P`$. Hence

~~~math
              \ln K_m(Q)=q f(m/q),\qquad f(m/q)/(m/q)=b_m.
~~~

Now $`m/q\ge2d`$ and $`f(2d)/(2d)\ge(\ln2)/2>b_m`$, so $`u=m/q>2d`$. The secant from $`2d`$ to $`u`$ has slope strictly below $`f(u)/u`$. Concavity gives $`f(m)/m<f(u)/u`$. Thus $`P`$ has strictly smaller determinant at the same width and belongs to the enlarged degree range. This rules out $`Q`$ regardless of $`q`$ or of the remainder $`r`$.

## The cyclotomic extension above the stable field

Let $`\alpha`$ be a root of a minimizer, $`E=\mathbb Q(\alpha)`$, and let $`u`$ be the lcm of the orders of all roots of unity occurring as quotients of conjugates (one if there are none). Put $`K=\mathbb Q(\alpha^u)`$, $`s=[K:\mathbb Q]`$, $`e=[E:K]`$ and $`H=\ln M(\alpha)`$. The $`s`$ values of $`\alpha^u`$ correspond to the classes of roots modulo torsion. No positive power merges any more classes. Each class has $`e`$ elements, and

~~~math
 \gamma=N_{E/K}(\alpha)=\xi\alpha^e,\qquad \xi\text{ a root of unity},\qquad
 \mathbb Q(\gamma^j)=K\ (j\ge1),\qquad \ln M(\gamma)=H.
~~~

Indeed different classes have nontorsion ratios after taking the products in each class. All the factors in one class have equal modulus, so multiplication preserves the total log measure. This identifies $`s`$ with the stable degree. [Class norm and stable degree](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-finite-list-of-polynomials-before-substitution)

In fact $`E=K(\mu_u)`$. Over $`K(\mu_u)`$ the splitting field of $`T^u-\alpha^u`$ is $`K(\mu_u,\alpha)`$. Its Galois orbit on $`\alpha`$ consists of $`\alpha\mu_l`$ for a divisor $`l`$ of $`u`$. If $`l>1`$, conjugating this orbit makes the entire rational root set invariant under $`\mu_l`$. Its nonzero constant coefficient then forces a polynomial in $`X^l`$, already excluded. Thus $`\alpha\in K(\mu_u)`$. This extension of $`K`$ is abelian, so $`E/K`$ is Galois. The ratios of the relative conjugates with $`\alpha`$ therefore lie in $`E`$ and generate $`\mu_u`$. Indeed the ratios within all other classes are conjugates of quotients of these ratios, and conjugation preserves their orders. This proves the reverse inclusion. If $`\alpha`$ is real, $`E\subset\mathbb R`$ forces $`u\le2`$. Thus $`E=K`$ and all relative classes are singletons whenever the minimal polynomial has a real root.

This identifies a finite set of possible torsion data at width $`m`$. Put $`L=\mathbb Q(\mu_u)`$ and $`D=[E:L]=es/\varphi(u)`$. The relative height bound over abelian base fields gives

~~~math
       \varphi(u)\le H\,\frac{(\ln(2D))^4}{(\ln\ln(5D))^3}
                    =O\!\left(\frac{(\ln m)^4}{(\ln\ln m)^3}\right).
~~~

Here $`H/(es)`$ is the absolute logarithmic height and $`D\le m/2`$. The function of $`D`$ in the bound is eventually increasing and the remaining finite range is bounded. Even the elementary inequality $`u\le2\varphi(u)^2`$ then gives a polylogarithmic search range for the *joint* order of the ratios. One can enumerate $`G=\mathrm{Gal}(E/K)`$ as a subgroup of $`(\mathbb Z/u)^\times`$ acting on $`L`$, and the injective maps $`x_g=g(\alpha)/\alpha\in\mu_u`$ satisfying $`x_{gh}=x_g\,g(x_h)`$. For each choice, some $`y\in L^\times`$ satisfies $`g(y)/y=x_g`$. For example choose $`z\in L`$ so $`y=\sum_gx_g^{-1}g(z)\ne0`$ using linear independence of the distinct field automorphisms. The cocycle identity gives the required transformation. Then $`\alpha/y\in K`$, and $`\gamma=N_{L/L^G}(y)(\alpha/y)^e`$. The stable field and its unit problem still vary. [Relative Dobrowolski estimate, Jenvrin, Theorem 2.2](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1329.pdf#page=4)

## How much ordinary degree can lie above one stable field

The two-basis bound gives $`H\le b_m/2<0.163`$ and $`\ln C_m\ge2mH+es(\ln2-4H)`$. Applying the upper bound at the same width to $`\gamma`$ of degree $`s`$ proves

~~~math
             e\le \frac{\ln m}{\ln2-4H}<25\ln m.
~~~

There is an additional measure saving unless $`K`$ contains every $`e`$-th root of unity. Put $`w=|\mu_e(K)|`$. In $`F=K(\mu_\infty)`$, choose $`\delta`$ with $`\delta^e=\gamma`$ using $`\gamma=\xi\alpha^e`$. There exists $`b\in K`$ with $`b^e=\gamma^w`$. For a direct proof, let $`G=\mathrm{Gal}(F/K)`$, write $`\chi(g)`$ for the action on $`\mu_e`$ in the exponent, and put $`x_g=g(\delta)/\delta\in\mu_e`$. Commutativity gives $`x_g^{\chi(h)-1}=x_h^{\chi(g)-1}`$. The gcd of $`e`$ and all $`\chi(h)-1`$ equals $`w`$, since it counts the $`e`$-th roots fixed by $`G`$. A Bézout combination of finitely many of these integers expresses $`w`$. Multiplying the commutation identities to the corresponding powers gives $`x_g^w=g(\eta)/\eta`$ for some fixed $`\eta\in\mu_e`$. Thus $`b=\delta^w/\eta\in K`$ has the desired power. The unit $`b`$ generates $`K`$ because $`\gamma^w`$ does, and its log measure is $`H_0=wH/e`$.

Comparison with this degree-$`s`$ competitor gives both

~~~math
 \begin{split}
 s\ln m &\ge 2m(e/w-1)H_0+es(\ln2-4H),
 \\ b_n-b_m &\le \frac{s\ln n}{n}-2(e/w-1)H_0\qquad(n\ge B).
 \end{split}
~~~

With $`g(m)=(\ln\ln m/\ln m)^3`$, Louboutin's bound gives $`H_0\ge(9/4-o(1))g(m)`$ uniformly for $`s\le m/2`$, by eventual monotonicity of $`g`$ and the positive bound in bounded degree. Thus every minimizer with $`e>w`$ must already satisfy $`s\ge(9/2-o(1))(e/w-1)m(\ln\ln m)^3/(\ln m)^4`$. Below that range the remaining torsion classes have $`e=w`$ and $`\mathbb Q(\mu_e)\subseteq K`$. [Louboutin's height bound as stated by Voutier, page 2](https://arxiv.org/pdf/1211.3110#page=2)

## Relative norms in the stable field

An abelian subgroup $`A\subseteq\mathrm{Aut}(K/\mathbb Q)`$ gives a further effective reduction. Some subgroup $`J\subseteq A`$ with cyclic quotient of order at most $`\exp(A)`$ has $`\beta=N_{K/K^J}(b)`$ nontorsion. Indeed consider the nonzero class of $`b`$ in the complexified multiplicative group $`(K^\times/\mu(K))\otimes_{\mathbb Z}\mathbb C`$. The span of its $`A`$-orbit is a sum of character spaces. Choose a character with nonzero component and take its kernel for $`J`$. The sum over $`J`$ multiplies this component by $`|J|`$, so the norm class survives. Its degree is at most $`s\exp(A)/|A|`$ and its log measure at most $`H_0`$, by the positive-part inequality on every block of embeddings. In the preceding comparisons $`s\ln(n)`$ can therefore be replaced by $`s\exp(A)\ln(n)/|A|`$ on the upper-bound side. In particular every minimizer satisfies

~~~math
                        e\frac{|A|}{\exp(A)}<25\ln m.
~~~

More generally, from $`b`$ one may repeatedly pass to any nontorsion norm to a proper subfield, taking the product in each torsion class after each step. The field degree drops at each proper norm and the log measure does not increase. This terminates at a unit $`v`$ of stable degree $`j=[\mathbb Q(v):\mathbb Q]`$ whose norms to all proper subfields are torsion. Every such terminal choice gives $`b_n-b_m\le j\ln(n)/n-2(H-\ln M(v))`$. Thus the dyadic test below may use the least such terminal degree among all minimizing roots and descent choices. A terminal field has only cyclic abelian subgroups of automorphisms, by the character argument. [Proper-subfield norm descent and its finite computation](a-degree-cutoff-from-counts-at-half-the-degree.md)

## The revised dyadic target

Let $`a_m`$ be the least stable degree among factors attaining $`C_m`$. Using $`\gamma`$ gives $`b_n-b_m\le a_m\ln(n)/n`$ for all $`m,n\ge B`$. Consequently all the dyadic inequalities in the coefficient proof hold with $`a_m`$ in place of the least ordinary degree. In particular if the infimum of nontorsion unit measures equals one, then

~~~math
 \limsup_{k\to\infty}
 \frac{a_{2^k}(\ln 2^k)^5}{2^k(\ln\ln 2^k)^3}\ge\frac{27\ln2}{4}.
~~~

An explicit bound $`a_{2^k}\le A\,2^k/(k\ln2)^5`$ from a specified index would give a positive uniform gap by the same terminating computation. Such a bound remains open. [Dyadic telescoping and the explicit gap formula](the-mahler-infimum-from-an-integer-generating-function-of-binary-relations.md#one-minimizing-degree-on-the-dyadic-grid-suffices)
