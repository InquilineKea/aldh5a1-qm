#!/bin/bash
./go.sh run/sp_rcconn.out env/bin/python sp.py run/OXY_RCconn.xyz run/OXY_RCconn
./go.sh run/sp_oxy.out env/bin/python sp.py run/OXY.opt.xyz run/OXY
./go.sh run/sp_add19.out env/bin/python sp.py run/OXYs.scan08.opt.xyz run/OXYs.scan08
./go.sh run/sp_24.out env/bin/python sp.py run/OXYs.scan04.opt.xyz run/OXYs.scan04
