# When two local factor degrees force an irreducible doubled-binomial section

Let $a=2\cdot3^v$ with $v\ge0$, and suppose $b>a$ and $N=a+b$ are odd primes with $b\ne3$. For either $\epsilon\in\{-1,1\}$ put

$$
 W(T)=T^N-2T^b-2\epsilon T^a+\epsilon,\qquad
 Q(T)=W(T)/(T+\epsilon).
$$

These exponents are primitive. Write $D=N-1$, $u=\operatorname{ord}_N(2)$, $w=\operatorname{ord}_b(3)$, and $L=\operatorname{lcm}(u,w)$. There is a single irreducible factor of $Q$ distinguished by its reduction at three. Every other irreducible factor has degree divisible by $L$. The distinguished factor has degree congruent to $D$ modulo $L$. In particular,

$$
                      L\ge D\quad\Longrightarrow\quad
                      Q\text{ is irreducible over }\mathbb Q.            \tag{1}
$$

More generally, write $m=D-L\lfloor(D-1)/L\rfloor$, the least positive residue of $D$ modulo $L$. Every nontorsion root $\alpha$ of $W$ satisfies

$$
                M(\alpha)\ge1+\frac{0.31m}{24N}.                      \tag{2}
$$

Thus all such roots have a common positive measure gap whenever $m/N$ has a positive lower bound. The combined order condition in (1) can hold when each individual order is less than two percent of its prime. Previous all-exponent estimates bound the measure using the two normalized orders separately. [Order bound at two](../../solved-conjectures/research/lehmer-mahler-measure/which-spans-of-the-weighted-four-term-relation-force-binary-growth.md) · [Order bound at three](../../solved-conjectures/research/lehmer-mahler-measure/how-reduction-modulo-three-detects-growth-in-the-four-term-family.md)

## Which factor contains the branch at three

Since $a$ is even and $b,N$ are odd, $W(-\epsilon)=0$. Modulo two the polynomial is $T^N-1$, with simple roots. Removing $T+\epsilon$ consumes the linear factor. The remaining roots have order $N$, and all their irreducible degrees over $\mathbb F_2$ are $u$ by the orbit of the Frobenius map. Every rational irreducible factor of the monic $Q$ therefore has degree divisible by $u$.

Modulo three the factorization is

$$
                W(T)=(T^2+1)^{3^v}(T^b+\epsilon).
$$

These factors are coprime, since a root of $T^2+1$ has order four and its odd $b$th power cannot be $\pm1$. The second factor is squarefree since $b\ne3$. After scaling its roots by $-\epsilon$ and removing the linear root, all remaining roots have order $b$ and residue degree $w$.

Hensel factorization lifts the first branch to a single *irreducible* factor of degree $a$ over $\mathbb Q_3$. Indeed, in the unramified quadratic extension $\mathbb Q_3(i)$ with $i^2=-1$, the reductions at $i$ and $-i$ are distinct and have multiplicity $3^v$ each. The corresponding Hensel factors are monic of degree $3^v$. Because $i^a=-1$,

$$
                      W(i)=3(\epsilon-i^b)
$$

has valuation exactly one. Every other Hensel factor is a unit at $i$. Translating the factor over $i$ by $T\mapsto T+i$ therefore gives a monic polynomial reducing to $T^{3^v}$ and having constant coefficient of valuation one. It is Eisenstein over this unramified quadratic field. The unramified involution exchanges it with its distinct irreducible conjugate at $-i$, proving irreducibility of their product over $\mathbb Q_3$.

That product occurs with multiplicity one and divides exactly one rational irreducible factor of $Q$. Every other rational factor is made up over $\mathbb Q_3$ of factors of degree $w$, by the squarefree reduction on the second branch. Its degree is thus divisible by both $w$ and $u$. Counting all factors with multiplicity proves the degree congruences and (1). In particular each degree is at least $m$. A monic noncyclotomic irreducible divisor of this four-term polynomial has Mahler measure at least $1+0.31\deg(f)/(4!N)$, proving (2). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

| $a$ | $b$ | $N$ | $\operatorname{ord}_N(2)$ | $\operatorname{ord}_b(3)$ | $L$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 109279 | 109297 | 1012 | 934 | 472604 |
| 486 | 165313 | 165799 | 151 | 1968 | 297168 |
| 1458 | 108793 | 110251 | 350 | 1511 | 528850 |
| 18 | 22093 | 22111 | 201 | 789 | 52863 |

All four rows satisfy (1). The following PARI/GP checks use exact primality and multiplicative orders. The implication (1) concerns each admissible pair and does not require an infinitude assertion about the displayed prime pattern.

```gp
rows = [[18,109279,1012,934],[486,165313,151,1968],[1458,108793,350,1511],[18,22093,201,789]];
checkrow(r) = {
  my(a=r[1], b=r[2], N=a+b, u=r[3], w=r[4]);
  if(!isprime(b) || !isprime(N), error("prime test"));
  if(znorder(Mod(2,N)) != u || znorder(Mod(3,b)) != w, error("order test"));
  if(lcm(u,w) < N-1, error("degree test"));
};
for(i=1,#rows,checkrow(rows[i]))
```

## When the two branches for the other middle sign join

For $v\ge2$, put $q=3^v$ and consider $W_+(T)=T^N+2T^b+2\epsilon T^a+\epsilon$. If $3\mid\gcd(u,w)$, every conclusion (1) and (2) holds for this sign as well. This applies in the last row of the table.

It suffices to take $\epsilon=1$, since replacing $T$ by $-T$ interchanges the two choices after an overall sign. Now $Q_+=W_+/(T+1)$ has two distinguished factors over $\mathbb Q_3$. Indeed $W_+$ reduces to $(T-1)^q(T+1)^q(T^b-1)$. In $Q_+$ the residue roots $1,-1$ have multiplicities $q+1,q-1$, respectively. Each gives a single irreducible Hensel factor of its indicated degree, by the same translated Eisenstein argument. In fact

$$
 Q_+(1)=3,\qquad Q_+(-1)=W_+'(-1)=3b-a .
$$

Both values have valuation one since $9\mid a$ and $3\nmid b$. Every other factor over $\mathbb Q_3$ has degree $w$. Modulo two the argument giving $u\mid\deg f$ still applies. If $3$ divides $u$ and $w$, neither distinguished local factor can occur by itself inside a rational factor, since $q-1$ and $q+1$ are both nonzero modulo three. The two local factors therefore belong to one rational factor, and all others have degree divisible by $L$.

More generally, define $d_-,d_+$ as the least positive solutions to $u\mid d_\pm$, $d_\pm\equiv q\pm1\pmod w$, with value $+\infty$ if the congruences have no solution. Distinct global factors containing the two branches would have degrees at least $d_-$ and $d_+$, respectively. Consequently $d_-+d_+>D$ suffices to put the branches in the same rational factor, with the same conclusions (1) and (2). In the third table row $d_-=381500$ and $d_+=257600$ both exceed $D=110250$.

## The Mahler contribution of each exterior root

The following estimate holds at both middle signs without any primality assumption. Let

$$
     W_s(T)=T^{a+b}+2sT^b+2s\epsilon T^a+\epsilon,
     \qquad s\in\{-1,1\},\qquad g=b/a\ge8 .
$$

For every monic factor $f$ and its number $k_f$ of roots outside the unit circle, counted with multiplicity,

$$
      a\ln M(f)=k_f\ln2+O(k_f\,2^{-g}).                              \tag{3}
$$

The constant is absolute. There are exactly $a$ exterior roots in the entire polynomial. Thus in the irreducible cases of (1), for $g\ge8$ the nontorsion factor captures all of them and $\ln M(Q)=\ln2+O(2^{-g})$. This refines the whole-polynomial estimate in this binomial family and applies factor by factor. [General reciprocal end-block estimates](../../solved-conjectures/research/lehmer-mahler-measure/periods-and-exterior-roots-of-reciprocal-end-blocks.md) · [Pole limit for a Salem root](../../solved-conjectures/research/lehmer-mahler-measure/a-pisot-generator-and-the-exponent-ratio-for-four-term-salem-witnesses.md)

For an exterior root $x$, put $z=x^a$ and $r=|z|>1$. Its equation reads

$$
     r^g=\left|\frac{1+2sz}{2s+z}\right|,\qquad
     \left|\frac{1+2sz}{2s+z}\right|^2
         =1+\frac{3(r^2-1)}{|2s+z|^2}.
$$

For $1<r\le3/2$ the maximum at fixed $r$ is $(2r-1)/(2-r)$. The derivative of its logarithm with respect to $\ln r$ is $2r/(2r-1)+r/(2-r)\le5$, while the logarithm vanishes at $r=1$. This excludes this whole interval when $g\ge8$. For $r>3/2$, using that $(1+2r)r^{-g}$ decreases in $r$, we get

$$
    |2s+z|\le (1+2r)r^{-g}\le\delta_g=4(3/2)^{-g}.
$$

In particular $2-\delta_g\le r\le2+\delta_g$. Substituting these bounds back gives $|2s+z|=O(2^{-g})$, since $(1-\delta_g/2)^{-g}$ is uniformly bounded for $g\ge8$. Taking logarithms of $r$ and summing proves (3).

On the circle $|x|=(3/2)^{1/a}$ the term $x^b(x^a+2s)$ has modulus at least $(3/2)^g/2>4$. The rest has modulus at most $4$. Rouché's theorem counts exactly $b$ roots inside this circle, since the dominant term has a zero of order $b$ at zero and its other zeros have $|x|^a=2$. The preceding exclusion between the two circles proves that exactly $a$ roots are exterior. Outside the arithmetic restrictions in (1) and (2), individual factors could still capture a vanishing fraction of these roots. The general factor gap for the doubled-binomial family remains open.
