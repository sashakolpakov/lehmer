# Two minimal relations whose symmetric difference is dissociated

Use the weights $1,x,\ldots,x^{n-1}$ in a field of characteristic different from two. A set of positions is dissociated if all its binary sums are distinct. A **circuit** here is a minimal set that is not dissociated, with no matroid assumption. Thus it is the support of a relation with coefficients $\pm1$ on that support, and no proper subset has a nonzero signed relation in any signs. This minimality is stronger than requiring that no proper subsum vanishes in the given signs.

## The finite obstruction

Write $r$ for the largest dissociated size. Suppose $x$ has order at least $n$. If $`r<n/16`$, there exist two different circuits $C,D$ such that

~~~math
       \boxed{\qquad |C\cup D|\le r+2,\qquad
                   C\mathbin{\triangle}D\ \text{is dissociated}.\qquad} \tag{1}
~~~

In fact $C\cup D$ lies inside a largest dissociated mask plus at most two other positions. The conclusion holds already at $`r<n/8`$ if the powers are distinct up to sign, and at $`r<n/4`$ if every set of at most four positions is dissociated.

In particular the [exponential bound for regular matroids](linear-rank-when-the-dissociated-subsets-of-powers-form-a-regular-matroid.md#the-growth-theorem) holds if dissociation is represented by **any binary matroid**, meaning that its independent sets can be represented over $`\mathbb F_2`$. Indeed the symmetric difference of two different circuits then has column sum zero in that representation, so it contains a circuit. The theorem also works without a representation if one verifies just this last test on the indicated small unions.

At a first failure of the [dissociated version of the theta test](a-theta-series-from-square-numbers-of-rows-in-one-prime-cycle.md#the-integer-crossing-and-the-return-to-finite-groups) with $L\ge8$, the word has length $Lr+1$ and is distinct up to sign. Thus (1) is compulsory.

## The two overlapping equations

For the circuits in (1), let $A=C\setminus D$ and $B=D\setminus C$. Divide $C\cap D$ into the sites $H$ where the two signs agree and the sites $K$ where they differ. Use the same letters for the sums on those sets in the signs of $C$ on $A,H,K$ and of $D$ on $B$. Then

~~~math
    \begin{aligned}
     A+H+K&=0,\qquad B+H-K=0,
     \\ A+B&=-2H,\qquad A-B=-2K .
    \end{aligned}                                                     \tag{2}
~~~

All four sets are nonempty. Minimality gives this for $A,B$. If either $H$ or $K$ were empty the second line would contradict dissociation of $A\cup B$. The set $H\cup K$ is itself dissociated, as a proper subset of $C$.

In particular each of the two circuits has both a shared site at which cancellation is possible and a shared site at which the same subtraction doubles the coefficient. Any simultaneous choice of orientations has this conflict. Circuits have unique signs up to reversal, since the difference of two signings divided by two would otherwise give a signed relation on a proper nonempty subset.

## From the local condition to a totally unimodular matrix

We prove the contrapositive for any finite list in an abelian group with no element of order two. Suppose that whenever two distinct circuits lie in a maximum dissociated mask together with at most two more positions, their symmetric difference contains a circuit. We show that the family of dissociated sets is represented by a totally unimodular matrix. We do not need an exchange axiom as input.

Take any maximum $M$. For a position $x$ outside $M$ there is exactly one circuit $`C_x`$ on $`M\cup\{x\}`$. Existence follows from maximality. Two would both contain $x$ and have symmetric difference inside $M$, which is impossible. Normalize the circuit relation to express the weight at $x$ on $M$. This expression has unique signs by the argument after (2). We only use the expression of **minimal support under inclusion**. A signed expression using additional sites need not be unique. Use the coordinate vectors at positions of $M$ itself.

Consider outside positions $x,y$ such that $`C_x,C_y`$ intersect. Their symmetric difference contains a circuit $Z$. This circuit must use both $x,y$, since a circuit using just one would have to be its old circuit, which meets the removed intersection. Moreover $Z$ equals the whole symmetric difference. Indeed $`Z\mathbin{\triangle}C_x`$ contains a circuit on $`M\cup\{y\}`$, necessarily $`C_y`$, so $`C_y\setminus C_x\subseteq Z`$. The reverse roles give the other inclusion.

We claim the two expressions on $M$ have the same relative sign on every shared coordinate. Write them after orienting the weights on $M$ as

~~~math
                      x=A+H+K,\qquad y=B+H-K ,
~~~

with $A,B$ sums on the exclusive sites of $M$ and $H,K$ sums on the shared sites. The circuit $Z$ gives an expression $x\pm y$ on exactly the sites of $A,B$, with coefficients $\pm1$ on each. Substituting the two expressions and subtracting, the coefficients on $A,B$ are all even, of magnitude at most two. The shared part is $2H$ or $2K$. If both $H,K$ have nonempty supports, dividing by two gives a nonzero signed relation on $M$, a contradiction. This proves the claim.

Replace a site $i$ of $`C_x\cap M`$ by $x$. This gives another maximum since the only old circuit in $`M\cup\{x\}`$ was destroyed. The ordinary pivot of the expression matrix gives exactly the minimal circuit expressions on the new maximum. In fact for a column $y$ using $i$, the relative sign agreement cancels **all** shared coordinates. The resulting support including $y$ is $`C_x\mathbin{\triangle} C_y=Z`$, and the remaining coefficients are signed. A column not using $i$ keeps its circuit. The displaced site uses $`C_x`$ solved for $i$.

Start with the matrix of these columns on $M$. Every rational column basis is reached by such pivots. If the current basis differs from a target basis, some target column has a nonzero entry on a current site outside the target, by independence. Exchanging there increases their intersection. Each pivot has determinant of absolute value one, proving that every full minor is zero or signed one. Every nonzero smaller minor extends to a full one by adjoining the unused coordinate vectors. Thus the matrix is totally unimodular.

Every independent set in this matrix extends to a basis reached by pivots and is therefore dissociated. Conversely, on a minimally dependent set extend all but one column to a basis. The last column has a signed expression involving only that set, which is also valid on the original weights by the pivot argument. This gives a signed relation. Consequently the represented independent sets are precisely the dissociated sets. Since integer minors of magnitude one stay nonzero over every field, this gives a regular matroid.

The [linear rank theorem](linear-rank-when-the-dissociated-subsets-of-powers-form-a-regular-matroid.md#the-growth-theorem) proves (1) by contraposition. This argument reduces the failure of regularity to an explicit pair of overlapping minimal relations. It does not rule out such pairs at small rank.
