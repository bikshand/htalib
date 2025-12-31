#!/bin/csh -f
echo "Running gdb on node `hostname`"
echo "LAMRANK=$LAMRANK"

if ("$LAMRANK" == "2") then
   xterm -geometry 120x25-0+0 -e gdb $*
else
   $* 8
endif

echo "Terminated gdb on node `hostname`"
exit

