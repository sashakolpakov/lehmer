# Sharp weighted mask fractions for exponent gcds down to one sixth of the width

A mask of the first $n$ powers of a nontorsion algebraic unit passes if the nonempty subsets with any one sum have total weight at most one, giving each subset $S$ weight $2^{-|S|}$. For native minimal polynomials of exponent gcd exactly $h$, let $D(n,h)$ be the worst case of the largest passing mask size. Write $B(n,h)$ for the same minimum when the empty subset also contributes its weight one at zero.

For $h\ge\lceil n/6\rceil$, put $q=\lfloor n/h\rfloor$, $u=n-qh$, and take
```math
       (c_0,c_1,c_2,c_3,c_4,c_5,c_6)=(0,1,2,3,3,4,4).
```
Define $E(n,h)$ as the sum of the $c_j$ over the $h$ residue classes of sites modulo $h$, where $j$ is the number of sites in the class. Thus $E(n,h)=(h-u)c_q+u c_{q+1}$, omitting the second term when $u=0$. At every such width and stride,
```math
            B(n,h)=E(n,h),\qquad E(n,h)\le D(n,h)\le E(n,h)+5.       \tag{1}
```
At every width and every exponent gcd $h\ge n/6$, at least $\lceil2n/3\rceil$ sites pass the original nonempty weighted cap: each $c_j\ge 2j/3$ for $0\le j\le6$. The fraction $2/3$ is sharp asymptotically at $n=6h$. At $n=5h$ the sharp leading fraction is $4/5$. The additive five is attained for arbitrarily large $h$. These are native extrema. A certified mask transfers to any finite prime prefix with the same binary collision partition. [Original weighted test and transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)

For $h/n\to\lambda$ with $h\ge\lceil n/6\rceil$ the fixed-stride fraction, and the worst fraction when *any* exponent gcd at least $\lceil\lambda n\rceil$ is permitted, are as follows.

| Range of $\lambda$ | Fixed-stride fraction | Lower-cutoff fraction |
| --- | --- | --- |
| $1/6\le\lambda\le3/16$ | $4\lambda$ | $4\lambda$ |
| $3/16\le\lambda\le1/5$ | $4\lambda$ | $3/4$ |
| $1/5\le\lambda\le1/4$ | $1-\lambda$ | $3/4$ |
| $1/4\le\lambda\le1/3$ | $3\lambda$ | $3\lambda$ |
| $\lambda\ge1/3$ | $1$ | $1$ |

Indeed $E(n,h)/n$ interpolates the two row sizes in (1). In the interval from $1/5$ to $1/4$, a five-site row retains four sites and a four-site row retains three, giving $1-h/n$. Minimizing the fixed-stride function over all larger relative strides gives the right column; rounding the interval endpoints to integers costs $O(1)$ sites.

## Where the first finite failure occurs

Over every nontorsion unit the exact extrema for one ordinary row are listed below. Peak mass excludes the empty subset, and the two mask columns give the minimum of the maximum mask sizes with their indicated conventions.

| Row length | Largest peak mass | Mask, nonempty subsets | Mask, empty included |
| --- | --- | --- | --- |
| 1 | $1/2$ | 1 | 1 |
| 2 | $1/2$ | 2 | 2 |
| 3 | $3/4$ | 3 | 3 |
| 4 | $3/4$ | 4 | 3 |
| 5 | $7/8$ | 5 | 4 |
| 6 | $9/8$ | 5 | 4 |

The first failure of the original full mask is width six. At $\theta^3=\theta+1$ the target $\theta^5$ has exactly the four representations $\theta^5$, $1+\theta^4$, $\theta^2+\theta^3$, and $1+\theta+\theta^2$, totaling $9/8$. The only two six-site failing polynomials are $T^3-T-1$ and $T^3+T^2-1$.

For the empty-included mask sizes it is instead $T^3+T+1$ and $T^3+T^2+1$ that attain **every** minimum $c_j$, and these two are the only minimizers at lengths four and six. At length five the additional minimizers are $T^4+T^3+1$, $T^4+T^3+T^2+1$, $T^4+T+1$, and $T^4+T^2+T+1$. The computation below is exhaustive: any genuine collision yields a nonzero signed difference of at most the row length divisible by the native minimal polynomial. Without a collision every mask passes.

## Irreducible substitutions of the same cubic at every stride

Let $v>1$ be the positive root of $T^3-T^2-1$. Its real cubic field has discriminant $-31$ by the rational-root test and the squarefree polynomial discriminant. There is no positive unit $w$ in this field strictly between $1$ and $v$. Such a unit would generate the field, and its two nonreal conjugates would have modulus $w^{-1/2}$. Write its minimal polynomial as $T^3-aT^2+bT-1$. Since $1<w<v<3/2$, the trace gives $`a\in\{0,1,2,3\}`$. In addition $b=aw-w^2+w^{-1}$ decreases strictly on $(1,v)$ since $2w+w^{-2}>3\ge a$. Its endpoint values are $a$ and $(a-1)v$. For $1\le a\le3$ they admit no intermediate integer. For $a=0$ the only possibility is $b=-1$, which would generate the cubic field of discriminant $-23$.

Now $-v$ and $-1/v$ are roots of the two empty-included extremal cubics. For $z_0$ equal to either, a proper monic factor of $T^h-z_0$ in this real embedded field of degree $0<j<h$ would have real constant coefficient of absolute value $v^{j/h}$ or $v^{-j/h}$. The coefficient is an algebraic unit as a product of units. By changing sign and taking an inverse if needed one obtains the excluded unit in $(1,v)$. Thus both substituted cubics remain irreducible over the rationals for all $h$, and their exponent gcd is exactly $h$.

## Passing the weight bound from rows to the whole list

At a root $z$ of any irreducible $P(T^h)$ of exponent gcd $h$, the degree over $\mathbb Q(z^h)$ is $h$. For the reading at $z$, different residues of the site indices modulo $h$ are therefore independent coordinates. With the empty subset included, the mass of a joint fiber is the product of its separate masses at $z^h$. Every row mask contributes mass at least one at zero when the empty subset counts. Hence a whole mask passes the empty-included cap exactly when each row passes. The table bounds the summed optimal row sizes from below by $E(n,h)$, and either extremal cubic realizes equality simultaneously on every row.

For the nonempty convention the same masks pass, giving the lower bound in (1). For the upper bound use $P=T^3+T+1$. A whole passing mask induces a nonempty-passing mask on each row by fixing the other rows empty. A row whose size exceeds $c_j$ must therefore fail the empty-included cap at zero. Among the first six sites the only nonempty zero subsets at this cubic are the three shifts of the support of $1+T+T^3$. A one-site surplus over $c_j$ thus makes the zero mass at least $9/8$. A two-site surplus can occur only by taking a full six-site row, whose zero mass is $11/8>(9/8)^2$. No row permits a larger surplus. If the sum of the positive surpluses is $s$, the mass of the full zero fiber is at least $(9/8)^s$. Since removing the empty subset must leave mass at most one, this gives $s\le5$.

For sharpness of the additive allowance put $n=3h+5$, $h\ge6$. Just five rows have length four. At every source except the two extremal cubics even the empty-included full masks pass on every row. At either cubic the full four-site zero mass is $9/8$ and its maximum nonzero mass is $9/16$; at three sites they are $1$ and $1/2$. Hence the full nonempty mask passes since the zero mass minus one is $(9/8)^5-1<1$ and every nonzero target has mass at most $(9/8)^5/2<1$. Here $D(n,h)=n=E(n,h)+5$. [First-failure offsets at radical roots](../2026-12-13/the-first-weighted-prefix-failure-at-power-preimages.md)

At $n=4h$ one also has the finite identity $D(4h,h)=3h+\min(5,h)$. At either extremal cubic keep all four sites in $m=\min(5,h)$ rows and the first three sites in every other row. The same mass calculation gives a passing mask, since $(9/8)^m<2$. All other reduced polynomials allow every site by the four-site table. The opposite inequality follows from (1) and the total number of sites.

At $n=5h$ the finite identity is $D(5h,h)=4h+\min(3,h)$. Only the six polynomials listed as five-site minimizers can fail on a full row with the empty subset included. In each, the full row has zero mass at most $5/4$ and maximum nonzero mass at most $9/16$. Each also admits a four-site mask with zero mass one and maximum nonzero mass $1/2$, as checked below. Choose $m=\min(3,h)$ full rows and use such a mask on the others. The zero mass is at most $(5/4)^3<2$. The maximum nonzero mass is at most the larger of $(9/16)(5/4)^2$ and $(1/2)(5/4)^3$, both less than one. For the reverse inequality use the cubic $T^3+T+1$, where a full five-site row contributes exactly $5/4$ at zero. Four full rows would give $(5/4)^4>2$, so at most three rows can gain a site over four.

At $n=6h$ one obtains $D(6h,h)=4h+\min(5,h)$. Every source except the two empty-included cubic minimizers has a strongly passing mask of size at least five in every row. At either cubic there is a five-site mask with zero mass $9/8$ and largest nonzero mass $9/16$, and a four-site mask with the respective masses $1$ and $1/2$. Using $\min(5,h)$ rows of the first kind gives the claimed lower bound by the four-site calculation. Estimate (1) supplies the upper bound when $h\ge5$. For $1\le h\le4$ use $T^{3h}-T^h-1$, irreducible at these four specified exponents. Each of its six-site rows at the positive cubic must omit at least one site, giving the upper bound $5h$.

## Exact row verification

This PARI/GP code sums integer weights with common denominator $2^k$. It enumerates all signed polynomial hosts, including zero padding, and all submasks through six sites.
```gp
word(i,k)=sum(j=0,k-1,bittest(i,j)*x^j);
candidates(k)={
  my(S=List());
  for(u=0,3^k-1,
    my(F=sum(j=0,k-1,((u\3^j)%3-1)*x^j));
    if(poldegree(F)<2,next);
    my(V=factor(F)[,1]);
    for(i=1,#V,if(V[i]!=x&&!poliscyclo(V[i]),listput(S,V[i]))));
  Set(Vec(S));
}
peak(W,k,mask,empty)={
  my(M=Map(),w=0,b=0);
  for(i=1-empty,2^k-1,
    if(bitand(i,mask)!=i,next);
    if(!mapisdefined(M,W[i+1],&w),w=0);
    w+=2^(k-hammingweight(i)); mapput(M,W[i+1],w); b=max(b,w));
  b/2^k;
}
opt(W,k,empty)={
  forstep(t=k,0,-1,for(m=0,2^k-1,
    if(hammingweight(m)==t&&peak(W,k,m,empty)<=1,return(t))));
}
P1=x^3+x+1;P2=x^3+x^2+1;C4=[x^4+x^3+1,x^4+x^3+x^2+1,x^4+x+1,x^4+x^2+x+1];
c=[1,2,3,3,4,4];d=[1,2,3,4,5,5];p=[1/2,1/2,3/4,3/4,7/8,9/8];
{
  for(k=1,6,
    my(V=candidates(k),mp=1/2,me=k,mn=k,S=List(),F=List());
    for(i=1,#V,
      my(Q=V[i],W=vector(2^k,j,lift(Mod(word(j-1,k),Q))));
      my(b=opt(W,k,1),a=opt(W,k,0),t=peak(W,k,2^k-1,0));
      mp=max(mp,t);me=min(me,b);mn=min(mn,a);
      if(b==c[k],listput(S,Q));if(a<k,listput(F,Q)));
    if([mp,mn,me]!=[p[k],d[k],c[k]],error("extrema"));
    if(k>=4&&Set(Vec(S))!=Set(concat([P1,P2],if(k==5,C4,[]))),error("minimizers"));
    if(k==6&&Set(Vec(F))!=Set([x^3-x-1,x^3+x^2-1]),error("failures")));
}
Q=x^3-x-1;
if(select(i->lift(Mod(word(i,6),Q))==x^2+x+1,[1..63])!=[7,12,17,32],error("positive cubic fiber"));
for(t=1,2,Q=[P1,P2][t];W=vector(16,j,lift(Mod(word(j-1,4),Q)));if(sum(i=0,15,(W[i+1]==0)/2^hammingweight(i))!=9/8,error("four-site zero"));M=Map();for(i=1,15,if(W[i+1]!=0,if(!mapisdefined(M,W[i+1],&z),z=0);mapput(M,W[i+1],z+1/2^hammingweight(i))));if(vecmax(Mat(M)[,2])!=9/16,error("four-site nonzero")));
if(select(i->word(i,6)%P1==0,[1..63])!=[11,22,44],error("six-site zero subsets"));
rowmasses(W,mask)={
  my(M=Map(), weight=0, zero=0, other=0);
  for(i=0,#W-1,
    if(bitand(i,mask)!=i,next);
    my(endpoint=W[i+1]);
    if(!mapisdefined(M,endpoint,&weight),weight=0);
    weight+=2^(-hammingweight(i));
    mapput(M,endpoint,weight);
    if(endpoint==0,zero=weight,other=max(other,weight));
  );
  [zero,other];
};
{
  foreach(concat([P1,P2],C4),Q,
    my(W=vector(32,j,word(j-1,5)%Q), full=rowmasses(W,31));
    if(full[1]>5/4 || full[2]>9/16,error("full five-site row"));
    if(Q==P1 && full[1]!=5/4,error("sharp upper bound"));
    if(!sum(m=0,31,hammingweight(m)==4 && rowmasses(W,m)==[1,1/2]),
      error("four selected sites"));
  );
}
{
  foreach([P1,P2],Q,
    my(W=vector(64,j,word(j-1,6)%Q));
    if(!sum(m=0,63,hammingweight(m)==5 && rowmasses(W,m)==[9/8,9/16]),
      error("five of six sites"));
    if(!sum(m=0,63,hammingweight(m)==4 && rowmasses(W,m)==[1,1/2]),
      error("four of six sites"));
  );
  for(h=1,4,if(!polisirreducible(x^(3*h)-x^h-1),error("small substitution")));
}
```
