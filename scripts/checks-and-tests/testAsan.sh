#!/bin/bash

YADE_EXECUTABLE=install/bin/yade-ci

#   - install/bin/yade-ci --test
#   - install/bin/yade-ci --check

echo "LD_PRELOAD == ${LD_PRELOAD}"
ls -la ${LD_PRELOAD}
echo "ASAN_OPTIONS == ${ASAN_OPTIONS}"
echo -e "\n\n=== Will now start test inside xterm to trick asan into printing output into gitlab pipeline ===\n\n"

mkdir -p test_asan

LOGFILE="test_asan/testAsan.txt"
tail -F ${LOGFILE} &
TAIL_PID=$!

echo -e "Log in file: ${LOGFILE}\ntail pid:${TAIL_PID}\n"

/usr/bin/xterm -l -xrm "XTerm*logFile:${LOGFILE}" -geometry 100x48+5+560  -e /bin/bash -c "${YADE_EXECUTABLE} --test"
/usr/bin/xterm -l -xrm "XTerm*logFile:${LOGFILE}" -geometry 100x48+5+560  -e /bin/bash -c "${YADE_EXECUTABLE} --check"

sleep 0.25
echo -e "******************************************\n*** Finished asan test ***\n******************************************\n"

kill -9 ${TAIL_PID}

# Not sure how to detect asan failure ???
#	if [[ ! -f asan_ok ]] ; then
#	    echo "Asan failure."
#	    exit 1
#	fi

