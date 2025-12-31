#!/bin/csh -f
echo "Running gdb on node `hostname`"
echo "RANK=$OMPI_MCA_ns_nds_vpid"

if ("$OMPI_MCA_ns_nds_vpid" == "0") then
   ddd $*
else
   $*
endif

echo "Terminated gdb on node `hostname`"
exit

