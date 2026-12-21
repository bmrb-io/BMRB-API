#!/usr/bin/env bash

if [[ $1 == "production" ]]; then
    echo "Production release..."
else
    echo "Development release..."
fi

if [[ $# -eq 0 ]]; then
  git describe --abbrev=0 > wsgi/bmrbapi/version.txt
  # PANAV (panav_rs) is built from the panav_rs submodule: check out the commit this one pins
  if ! git submodule update --init wsgi/bmrbapi/submodules/panav_rs; then
    echo "Checking out the panav_rs submodule failed."
    exit 2
  fi
  if ! sudo docker build -t webapi .; then
    echo "Docker build failed."
    exit 2
  fi
fi

echo "Deploying docker instance..."
sudo docker tag webapi pike.bmrb.wisc.edu:5000/webapi
sudo docker push pike.bmrb.wisc.edu:5000/webapi

if [[ $1 == "production" ]]; then
    echo "sudo docker pull pike.bmrb.wisc.edu:5000/webapi; sudo docker stop webapi; sudo docker rm webapi; sudo docker run -d --name webapi -p 9002:9000 -p 9003:9001 --restart=always -v /tmp/.s.PGSQL.5432:/tmp/.s.PGSQL.5432 -v /websites/webapi/logs:/opt/wsgi/logs -v /websites/webapi/configuration.json:/opt/wsgi/bmrbapi/configuration.json pike.bmrb.wisc.edu:5000/webapi" | ssh web@herring
    echo "sudo docker pull pike.bmrb.wisc.edu:5000/webapi; sudo docker stop webapi; sudo docker rm webapi; sudo docker run -d --name webapi -p 9002:9000 -p 9003:9001 --restart=always -v /tmp/.s.PGSQL.5432:/tmp/.s.PGSQL.5432 -v /websites/webapi/logs:/opt/wsgi/logs -v /websites/webapi/configuration.json:/opt/wsgi/bmrbapi/configuration.json pike.bmrb.wisc.edu:5000/webapi" | ssh web@blenny
else
    echo "sudo docker pull pike.bmrb.wisc.edu:5000/webapi; sudo docker stop webapi-devel; sudo docker rm webapi-devel; sudo docker run -d --name webapi-devel -p 9004:9000 -p 9005:9001 --restart=always -v /tmp/.s.PGSQL.5432:/tmp/.s.PGSQL.5432 -v /websites/webapi/logs:/opt/wsgi/logs -v /websites/webapi/configuration_debug.json:/opt/wsgi/bmrbapi/configuration.json pike.bmrb.wisc.edu:5000/webapi" | ssh web@blenny
    #sudo docker stop webapi
    #sudo docker rm webapi
    #sudo docker run -d --name webapi -p 9005:9001 --restart=always -v /tmp/logs:/opt/wsgi/logs -v /zfs/git/BMRB-API/server/wsgi/bmrbapi/configuration.json:/opt/wsgi/bmrbapi/configuration.json webapi
fi
