. "$(dirname "${BASH_SOURCE[0]}")/../profile.sh"
if [[ -z "${DOMAIN}" || ${DOMAIN} = "science.gc.ca" ]]; then
    . r.env.dot --arch amd64
fi
. r.load.dot rpn/code-tools/ENV/cdt-1.5.8/inteloneapi-2022.1.2
