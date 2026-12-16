gap> START_TEST("00load.tst");

# Loading the package does not start a Singular process
gap> not IsBoundGlobal( "Sing_Proc" ) or not IsStream( ValueGlobal( "Sing_Proc" ) );
true

#
gap> STOP_TEST("00load.tst");
