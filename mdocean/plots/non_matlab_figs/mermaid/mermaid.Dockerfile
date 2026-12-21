FROM minlag/mermaid-cli:latest

USER root
RUN apk add --no-cache fontconfig
COPY fonts/ /usr/share/fonts/charis-sil/
RUN fc-cache -f /usr/share/fonts/charis-sil \
    && fc-match "Charis SIL" | grep -q "Charis SIL"

USER mermaidcli