SRC_DIR="$(dirname $0)"
OLD_DIR=$PWD

cd $SRC_DIR/definitions/
zip -r -FS ../workflows.zip . -x "*/._*" "._*" "*.DS_Store" 1> /dev/null
cd $OLD_DIR
