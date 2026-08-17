#!/bin/bash
cd /root/autodl-tmp/virulence_portal

pkill -f gunicorn 2>/dev/null
nginx -s stop 2>/dev/null
sleep 2

# Gunicorn on internal port 5000
GUNICORN_PATH=$(which gunicorn 2>/dev/null || echo "/usr/local/bin/gunicorn")
$GUNICORN_PATH -w 4 -b 127.0.0.1:5000 --timeout 300 app:app --daemon --pid /tmp/gunicorn.pid

# Nginx on public-facing port 6006
nginx

echo "========================================"
echo " VirulenceDB Portal is LIVE"
echo "========================================"
echo " Public URL: https://u898706-ba27-ad9777f1.westc.seetacloud.com:8443"
echo " Local:      http://127.0.0.1:6006"
echo "========================================"
