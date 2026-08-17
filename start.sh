#!/bin/bash
cd /root/autodl-tmp/virulence_portal
export PYTHONPATH=/root/autodl-tmp/virulence_portal:$PYTHONPATH

# Kill existing
pkill -f "gunicorn.*virulence_portal"

# Start with 4 workers, bind to 0.0.0.0:5000
/root/.local/bin/gunicorn -w 4 -b 0.0.0.0:5000 --timeout 300 --access-logfile /root/autodl-tmp/virulence_portal/access.log --error-logfile /root/autodl-tmp/virulence_portal/error.log app:app &
