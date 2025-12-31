#!/bin/csh -f
echo "Running gdb on node `hostname`"
echo "LAMRANK=$LAMRANK"

if ("$LAMRANK" == "1") then
   xterm -geometry 120x25-0+0 -e gdb $*
else
   $*
endif

echo "Terminated gdb on node `hostname`"
exit

