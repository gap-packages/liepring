#############################################################################
##
##  Groebner bases and factorization via OSCAR. GAP reads this file once
##  OscarInterface is loaded, see Extensions in PackageInfo.g. It replaces
##  the Singular and GAP code paths of gap/singular.gi.
##
##  Oscar.iso_gap_oscar is of no use here: it assumes the indeterminates are
##  numbered 1..n, but LiePRing's are numbered from OFFSET_VARS+1 on.
##

BindGlobal( "LIEPRING_OSCAR", rec() );

LIEPRING_OSCAR.VectorQQ := JuliaType( Julia.Vector, [ Oscar_jl.QQFieldElem ] );
LIEPRING_OSCAR.VectorVectorInt :=
    JuliaType( Julia.Vector, [ JuliaType( Julia.Vector, [ Julia.Int ] ) ] );

# The numbers of the indeterminates in the polynomials in list, ascending;
# at least one, as groebner_basis rejects rings without generators.
LIEPRING_OSCAR.Indeterminates := function( list )
    local inds;
    inds := Set( Concatenation( List( list, OccuringVariableIndices ) ) );
    if IsEmpty( inds ) then inds := [ 1 ]; fi;
    return inds;
end;

# Polynomial ring over QQ whose i-th generator stands for the GAP
# indeterminate number inds[i]. For ascending inds, deglex on this ring is
# GAP's MonomialGrlexOrdering().
LIEPRING_OSCAR.PolynomialRing := function( inds )
    return Oscar_jl.polynomial_ring( Oscar_jl.QQ, Length( inds ) )[1];
end;

LIEPRING_OSCAR.ToOscar := function( R, inds, f )
    local e, exps;

    e := ExtRepPolynomialRatFun( f );
    exps := List( e{[ 1, 3 .. Length( e ) - 1 ]}, function( mon )
        local v, j;
        v := ListWithIdenticalEntries( Length( inds ), 0 );
        for j in [ 1, 3 .. Length( mon ) - 1 ] do
            v[ PositionSorted( inds, mon[j] ) ] := mon[ j + 1 ];
        od;
        return v;
    end );

    return R( LIEPRING_OSCAR.VectorQQ( e{[ 2, 4 .. Length( e ) ]} ),
              LIEPRING_OSCAR.VectorVectorInt( exps ) );
end;

LIEPRING_OSCAR.FromOscar := function( inds, f )
    local coeffs, exps, e, mon, i, j;

    # both iterate over the terms in the same order
    coeffs := JuliaToGAP( IsList,
        Julia.collect( Oscar_jl.AbstractAlgebra.coefficients( f ) ), true );
    exps := JuliaToGAP( IsList,
        Julia.collect( Oscar_jl.AbstractAlgebra.exponent_vectors( f ) ), true );

    e := [];
    for i in [ 1 .. Length( coeffs ) ] do
        mon := [];
        for j in [ 1 .. Length( inds ) ] do
            if exps[i][j] <> 0 then
                Append( mon, [ inds[j], exps[i][j] ] );
            fi;
        od;
        Append( e, [ mon, coeffs[i] ] );
    od;

    return PolynomialByExtRep( RationalFunctionsFamily( FamilyObj( 1 ) ), e );
end;

# Returns what ReducedGroebnerBasis( list, ORDER ) returns: the reduced
# Groebner basis is unique once its elements are monic and sorted.
LIEPRING_Groebner := function( list )
    local inds, R, I, G;

    if Length( list ) = 0 then return list; fi;

    inds := LIEPRING_OSCAR.Indeterminates( list );
    R := LIEPRING_OSCAR.PolynomialRing( inds );
    I :=Oscar_jl.ideal( R, GAPToJulia(
             List( list, f -> LIEPRING_OSCAR.ToOscar( R, inds, f ) ) ) );
    G := CallJuliaFunctionWithKeywordArguments( Oscar_jl.groebner_basis, [ I ],
             rec( ordering := Oscar_jl.deglex( R ),
                  complete_reduction := true ) );

    G := List( JuliaToGAP( IsList, Julia.collect( G ) ),
               f -> LIEPRING_OSCAR.FromOscar( inds, f ) );
    G := List( G, f -> f / LeadingCoefficientOfPolynomial( f, ORDER ) );
    Sort( G, MonomialComparisonFunction( ORDER ) );
    return G;
end;

# The irreducible factors of h with multiplicity, without the constant
# factor, like the Singular code path. pp is not needed here.
LIEPRING_Factors := function( pp, h )
    local inds, R, res, fac, g, i;

    inds := LIEPRING_OSCAR.Indeterminates( [ h ] );
    R := LIEPRING_OSCAR.PolynomialRing( inds );

    res := [];
    for fac in JuliaToGAP( IsList, Julia.collect(
                   Oscar_jl.factor( LIEPRING_OSCAR.ToOscar( R, inds, h ) ) ) ) do
        g := LIEPRING_OSCAR.FromOscar( inds, fac[1] );
        for i in [ 1 .. fac[2] ] do
            Add( res, g );
        od;
    od;
    return res;
end;
